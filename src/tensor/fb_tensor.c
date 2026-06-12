/**
 * fb_tensor.c — Tensor Operations Reference Implementation (Section 10)
 *
 * Sequential CPU reference implementations of hipTensor / cuTENSOR API.
 */

#include "../include/fb_tensor.h"
#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>

/* Kahan compensated summation: reduces FP rounding error from O(n·ε) to O(ε²·n) */
#define KAHAN_STEP(s, c, val) do { \
    double _ky = (double)(val) - (c); \
    double _kt = (s) + _ky; \
    (c)         = (_kt - (s)) - _ky; \
    (s)         = _kt; \
} while(0)

/* -------------------------------------------------------------------------
 * Internal helpers
 * ------------------------------------------------------------------------- */

/* Compute total number of elements from shape array */
static size_t _tensor_total(int ndim, const int *shape) {
    size_t total = 1;
    for (int i = 0; i < ndim; i++) total *= (size_t)shape[i];
    return total;
}

/* Convert flat index to multi-dim index */
static void _flat_to_multiidx(size_t flat, int ndim, const int *shape, int *idx) {
    for (int i = ndim - 1; i >= 0; i--) {
        idx[i] = (int)(flat % (size_t)shape[i]);
        flat   /= (size_t)shape[i];
    }
}

/* Convert multi-dim index (with given shape) to flat index */
static size_t _multiidx_to_flat(const int *idx, int ndim, const int *shape) {
    size_t flat = 0, stride = 1;
    for (int i = ndim - 1; i >= 0; i--) {
        flat   += (size_t)idx[i] * stride;
        stride *= (size_t)shape[i];
    }
    return flat;
}

/* =========================================================================
 * 10.1 Contractions
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_tensor_gemm(int M, int K, int N,
                            float alpha, const float *A, const float *B,
                            float beta, float *C) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    /* C = alpha*A*B + beta*C  (row-major) */
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            float acc = 0.0f;
            for (int k = 0; k < K; k++)
                acc += A[i * K + k] * B[k * N + j];
            C[i * N + j] = alpha * acc + beta * C[i * N + j];
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_gemm_d(int M, int K, int N,
                              double alpha, const double *A, const double *B,
                              double beta, double *C) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    for (int i = 0; i < M; i++) {
        for (int j = 0; j < N; j++) {
            double acc = 0.0, kc = 0.0;
            for (int k = 0; k < K; k++)
                KAHAN_STEP(acc, kc, A[i * K + k] * B[k * N + j]);
            C[i * N + j] = alpha * acc + beta * C[i * N + j];
        }
    }
    return FB_STATUS_SUCCESS;
}

/*
 * General contraction: iterate over all output indices, compute dot product
 * over contracted (shared) modes.
 */
FBR_EXPORT fb_status_t fb_tensor_contract(
    int ndim_A, const int *shape_A, const float *A,
    int ndim_B, const int *shape_B, const float *B,
    int ndim_C, const int *shape_C, float *C,
    float alpha, float beta,
    const int *modes_A, const int *modes_B, const int *modes_C) {

    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;

    /* Identify contracted (shared but not in C) and free modes */
    /* Approach: iterate all C elements, then for each sum over contracted modes */

    size_t total_C = _tensor_total(ndim_C, shape_C);

    /* Find contracted mode labels: in A and B but not in C */
    int contracted_modes[128], n_contracted = 0;
    for (int ia = 0; ia < ndim_A; ia++) {
        int m = modes_A[ia];
        int in_C = 0;
        for (int ic = 0; ic < ndim_C; ic++) if (modes_C[ic] == m) { in_C = 1; break; }
        if (!in_C) contracted_modes[n_contracted++] = m;
    }

    /* Shape of contracted modes */
    int contracted_shape[128];
    for (int ci = 0; ci < n_contracted; ci++) {
        for (int ia = 0; ia < ndim_A; ia++) {
            if (modes_A[ia] == contracted_modes[ci]) {
                contracted_shape[ci] = shape_A[ia];
                break;
            }
        }
    }
    size_t n_contracted_elems = 1;
    for (int ci = 0; ci < n_contracted; ci++) n_contracted_elems *= (size_t)contracted_shape[ci];

    int *c_idx   = (int*)calloc((size_t)ndim_C, sizeof(int));
    int *con_idx = (int*)calloc((size_t)(n_contracted > 0 ? n_contracted : 1), sizeof(int));
    if (!c_idx || !con_idx) { free(c_idx); free(con_idx); return FB_STATUS_ALLOC_FAILED; }

    for (size_t fc = 0; fc < total_C; fc++) {
        _flat_to_multiidx(fc, ndim_C, shape_C, c_idx);

        float acc = 0.0f;
        for (size_t fk = 0; fk < n_contracted_elems; fk++) {
            _flat_to_multiidx(fk, n_contracted, contracted_shape, con_idx);

            /* Build A flat index */
            int a_idx[128];
            for (int ia = 0; ia < ndim_A; ia++) {
                int mode = modes_A[ia];
                int found = 0;
                for (int ic = 0; ic < ndim_C; ic++) {
                    if (modes_C[ic] == mode) { a_idx[ia] = c_idx[ic]; found = 1; break; }
                }
                if (!found) {
                    for (int ci = 0; ci < n_contracted; ci++) {
                        if (contracted_modes[ci] == mode) { a_idx[ia] = con_idx[ci]; break; }
                    }
                }
            }
            /* Build B flat index */
            int b_idx[128];
            for (int ib = 0; ib < ndim_B; ib++) {
                int mode = modes_B[ib];
                int found = 0;
                for (int ic = 0; ic < ndim_C; ic++) {
                    if (modes_C[ic] == mode) { b_idx[ib] = c_idx[ic]; found = 1; break; }
                }
                if (!found) {
                    for (int ci = 0; ci < n_contracted; ci++) {
                        if (contracted_modes[ci] == mode) { b_idx[ib] = con_idx[ci]; break; }
                    }
                }
            }

            size_t fa = _multiidx_to_flat(a_idx, ndim_A, shape_A);
            size_t fb_idx = _multiidx_to_flat(b_idx, ndim_B, shape_B);
            acc += A[fa] * B[fb_idx];
        }
        C[fc] = alpha * acc + beta * C[fc];
    }

    free(c_idx);
    free(con_idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_contract_d(
    int ndim_A, const int *shape_A, const double *A,
    int ndim_B, const int *shape_B, const double *B,
    int ndim_C, const int *shape_C, double *C,
    double alpha, double beta,
    const int *modes_A, const int *modes_B, const int *modes_C) {

    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;

    size_t total_C = _tensor_total(ndim_C, shape_C);

    int contracted_modes[128], n_contracted = 0;
    for (int ia = 0; ia < ndim_A; ia++) {
        int m = modes_A[ia];
        int in_C = 0;
        for (int ic = 0; ic < ndim_C; ic++) if (modes_C[ic] == m) { in_C = 1; break; }
        if (!in_C) contracted_modes[n_contracted++] = m;
    }
    int contracted_shape[128];
    for (int ci = 0; ci < n_contracted; ci++) {
        for (int ia = 0; ia < ndim_A; ia++) {
            if (modes_A[ia] == contracted_modes[ci]) {
                contracted_shape[ci] = shape_A[ia]; break;
            }
        }
    }
    size_t n_contracted_elems = 1;
    for (int ci = 0; ci < n_contracted; ci++) n_contracted_elems *= (size_t)contracted_shape[ci];

    int *c_idx   = (int*)calloc((size_t)ndim_C, sizeof(int));
    int *con_idx = (int*)calloc((size_t)(n_contracted > 0 ? n_contracted : 1), sizeof(int));
    if (!c_idx || !con_idx) { free(c_idx); free(con_idx); return FB_STATUS_ALLOC_FAILED; }

    for (size_t fc = 0; fc < total_C; fc++) {
        _flat_to_multiidx(fc, ndim_C, shape_C, c_idx);
        double acc = 0.0, kc = 0.0;
        for (size_t fk = 0; fk < n_contracted_elems; fk++) {
            _flat_to_multiidx(fk, n_contracted, contracted_shape, con_idx);
            int a_idx[128], b_idx[128];
            for (int ia = 0; ia < ndim_A; ia++) {
                int mode = modes_A[ia]; int found = 0;
                for (int ic = 0; ic < ndim_C; ic++) if (modes_C[ic]==mode){a_idx[ia]=c_idx[ic];found=1;break;}
                if (!found) for (int ci=0;ci<n_contracted;ci++) if(contracted_modes[ci]==mode){a_idx[ia]=con_idx[ci];break;}
            }
            for (int ib = 0; ib < ndim_B; ib++) {
                int mode = modes_B[ib]; int found = 0;
                for (int ic = 0; ic < ndim_C; ic++) if (modes_C[ic]==mode){b_idx[ib]=c_idx[ic];found=1;break;}
                if (!found) for (int ci=0;ci<n_contracted;ci++) if(contracted_modes[ci]==mode){b_idx[ib]=con_idx[ci];break;}
            }
            size_t fa = _multiidx_to_flat(a_idx, ndim_A, shape_A);
            size_t fb2 = _multiidx_to_flat(b_idx, ndim_B, shape_B);
            KAHAN_STEP(acc, kc, A[fa] * B[fb2]);
        }
        C[fc] = alpha * acc + beta * C[fc];
    }
    free(c_idx); free(con_idx);
    return FB_STATUS_SUCCESS;
}

/* Tensor-times-matrix: mode product */
FBR_EXPORT fb_status_t fb_tensor_ttm(int ndim, const int *shape,
                           float alpha, const float *A,
                           const float *M, int mode, int new_dim,
                           float beta, float *C) {
    if (!A || !M || !C || mode<0 || mode>=ndim) return FB_STATUS_INVALID_ARG;

    /* Build output shape */
    int out_shape[64];
    for (int i = 0; i < ndim; i++) out_shape[i] = (i == mode) ? new_dim : shape[i];
    size_t total_out = _tensor_total(ndim, out_shape);

    int *o_idx = (int*)calloc((size_t)ndim, sizeof(int));
    int *a_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!o_idx || !a_idx) { free(o_idx); free(a_idx); return FB_STATUS_ALLOC_FAILED; }

    for (size_t fo = 0; fo < total_out; fo++) {
        _flat_to_multiidx(fo, ndim, out_shape, o_idx);
        double acc = 0.0, kc = 0.0;
        for (int r = 0; r < shape[mode]; r++) {
            for (int i = 0; i < ndim; i++) a_idx[i] = o_idx[i];
            a_idx[mode] = r;
            size_t fa = _multiidx_to_flat(a_idx, ndim, shape);
            /* M is rows=shape[mode], cols=new_dim, row-major */
            KAHAN_STEP(acc, kc, (double)A[fa] * (double)M[r * new_dim + o_idx[mode]]);
        }
        C[fo] = (float)((double)alpha * acc + (double)beta * C[fo]);
    }
    free(o_idx); free(a_idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_ttm_d(int ndim, const int *shape,
                              double alpha, const double *A,
                              const double *M, int mode, int new_dim,
                              double beta, double *C) {
    if (!A || !M || !C || mode<0 || mode>=ndim) return FB_STATUS_INVALID_ARG;
    int out_shape[64];
    for (int i = 0; i < ndim; i++) out_shape[i] = (i == mode) ? new_dim : shape[i];
    size_t total_out = _tensor_total(ndim, out_shape);
    int *o_idx = (int*)calloc((size_t)ndim, sizeof(int));
    int *a_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!o_idx || !a_idx) { free(o_idx); free(a_idx); return FB_STATUS_ALLOC_FAILED; }
    for (size_t fo = 0; fo < total_out; fo++) {
        _flat_to_multiidx(fo, ndim, out_shape, o_idx);
        double acc = 0.0, kc = 0.0;
        for (int r = 0; r < shape[mode]; r++) {
            for (int i = 0; i < ndim; i++) a_idx[i] = o_idx[i];
            a_idx[mode] = r;
            size_t fa = _multiidx_to_flat(a_idx, ndim, shape);
            KAHAN_STEP(acc, kc, A[fa] * M[r * new_dim + o_idx[mode]]);
        }
        C[fo] = alpha * acc + beta * C[fo];
    }
    free(o_idx); free(a_idx);
    return FB_STATUS_SUCCESS;
}

/* Tensor-times-vector: contracts one mode */
FBR_EXPORT fb_status_t fb_tensor_ttv(int ndim, const int *shape,
                           float alpha, const float *A,
                           const float *v, int mode,
                           float beta, float *C) {
    if (!A || !v || !C || mode<0 || mode>=ndim) return FB_STATUS_INVALID_ARG;
    /* Output shape: remove mode dimension */
    int out_shape[64]; int out_ndim = 0;
    for (int i = 0; i < ndim; i++) { if (i != mode) out_shape[out_ndim++] = shape[i]; }
    size_t total_out = _tensor_total(out_ndim, out_shape);
    int *o_idx = (int*)calloc((size_t)(out_ndim > 0 ? out_ndim : 1), sizeof(int));
    int *a_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!o_idx || !a_idx) { free(o_idx); free(a_idx); return FB_STATUS_ALLOC_FAILED; }
    for (size_t fo = 0; fo < total_out; fo++) {
        _flat_to_multiidx(fo, out_ndim, out_shape, o_idx);
        double acc = 0.0, kc = 0.0;
        for (int r = 0; r < shape[mode]; r++) {
            int oi = 0;
            for (int i = 0; i < ndim; i++) a_idx[i] = (i == mode) ? r : o_idx[oi++];
            size_t fa = _multiidx_to_flat(a_idx, ndim, shape);
            KAHAN_STEP(acc, kc, (double)A[fa] * (double)v[r]);
        }
        C[fo] = (float)((double)alpha * acc + (double)beta * C[fo]);
    }
    free(o_idx); free(a_idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_ttv_d(int ndim, const int *shape,
                              double alpha, const double *A,
                              const double *v, int mode,
                              double beta, double *C) {
    if (!A || !v || !C || mode<0 || mode>=ndim) return FB_STATUS_INVALID_ARG;
    int out_shape[64]; int out_ndim = 0;
    for (int i = 0; i < ndim; i++) { if (i != mode) out_shape[out_ndim++] = shape[i]; }
    size_t total_out = _tensor_total(out_ndim, out_shape);
    int *o_idx = (int*)calloc((size_t)(out_ndim > 0 ? out_ndim : 1), sizeof(int));
    int *a_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!o_idx || !a_idx) { free(o_idx); free(a_idx); return FB_STATUS_ALLOC_FAILED; }
    for (size_t fo = 0; fo < total_out; fo++) {
        _flat_to_multiidx(fo, out_ndim, out_shape, o_idx);
        double acc = 0.0, kc = 0.0;
        for (int r = 0; r < shape[mode]; r++) {
            int oi = 0;
            for (int i = 0; i < ndim; i++) a_idx[i] = (i == mode) ? r : o_idx[oi++];
            size_t fa = _multiidx_to_flat(a_idx, ndim, shape);
            KAHAN_STEP(acc, kc, A[fa] * v[r]);
        }
        C[fo] = alpha * acc + beta * C[fo];
    }
    free(o_idx); free(a_idx);
    return FB_STATUS_SUCCESS;
}

/* MTTKRP — reference implementation via Tucker unfolding */
FBR_EXPORT fb_status_t fb_tensor_mttkrp(int ndim, const int *shape,
                              const float *A,
                              const float *const *matrices,
                              int rank, int mode,
                              float *output) {
    if (!A || !matrices || !output || mode<0 || mode>=ndim) return FB_STATUS_INVALID_ARG;

    size_t rows = (size_t)shape[mode];
    /* Compute Khatri-Rao product size = product of all other dims */
    size_t kr_rows = 1;
    for (int i = 0; i < ndim; i++) if (i != mode) kr_rows *= (size_t)shape[i];

    /* Build KR product column by column */
    float *KR = (float*)calloc(kr_rows * (size_t)rank, sizeof(float));
    if (!KR) return FB_STATUS_ALLOC_FAILED;

    /* KR = matrices[ndim-1] ⊙ ... ⊙ matrices[0] (skip mode) */
    /* Initialize to 1 then multiply column-wise */
    for (size_t i = 0; i < kr_rows * (size_t)rank; i++) KR[i] = 1.0f;

    /* Iterate over all dimensions except mode (in reverse) */
    size_t block = 1;
    for (int d = ndim - 1; d >= 0; d--) {
        if (d == mode) continue;
        /* KR column j: KR[row,j] *= matrices[d][local_idx * rank + j] */
        for (size_t row = 0; row < kr_rows; row++) {
            int local_idx = (int)((row / block) % (size_t)shape[d]);
            for (int j = 0; j < rank; j++) {
                KR[row * (size_t)rank + (size_t)j] *= matrices[d][local_idx * rank + j];
            }
        }
        block *= (size_t)shape[d];
    }

    /* output = A_(mode) * KR  where A_(mode) is mode-unfolding (rows x kr_rows) */
    /* A_(mode)[i, k] = A at multi-index where mode-axis = i, remaining linearized = k */
    size_t total = _tensor_total(ndim, shape);
    int *a_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!a_idx) { free(KR); return FB_STATUS_ALLOC_FAILED; }

    /* Zero output */
    for (size_t i = 0; i < rows * (size_t)rank; i++) output[i] = 0.0f;

    for (size_t fa = 0; fa < total; fa++) {
        _flat_to_multiidx(fa, ndim, shape, a_idx);
        int row_i = a_idx[mode];
        /* compute kr_col index (same ordering as KR construction) */
        size_t kr_col = 0, b2 = 1;
        for (int d = ndim - 1; d >= 0; d--) {
            if (d == mode) continue;
            kr_col += (size_t)a_idx[d] * b2;
            b2 *= (size_t)shape[d];
        }
        for (int j = 0; j < rank; j++) {
            output[(size_t)row_i * (size_t)rank + (size_t)j] +=
                A[fa] * KR[kr_col * (size_t)rank + (size_t)j];
        }
    }
    free(KR); free(a_idx);
    return FB_STATUS_SUCCESS;
}

/* Hadamard (element-wise multiply) */
FBR_EXPORT fb_status_t fb_tensor_hadamard(int ndim, const int *shape,
                                float alpha, const float *A, const float *B,
                                float beta, float *C) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total; i++)
        C[i] = alpha * A[i] * B[i] + beta * C[i];
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_hadamard_d(int ndim, const int *shape,
                                  double alpha, const double *A, const double *B,
                                  double beta, double *C) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total; i++)
        C[i] = alpha * A[i] * B[i] + beta * C[i];
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 10.2 Permutation
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_tensor_permute(int ndim, const int *shape,
                               const float *input, const int *perm,
                               float *output) {
    if (!input || !output || !perm) return FB_STATUS_INVALID_ARG;

    /* Build output shape */
    int out_shape[64];
    for (int i = 0; i < ndim; i++) out_shape[i] = shape[perm[i]];
    size_t total = _tensor_total(ndim, shape);

    int *o_idx = (int*)calloc((size_t)ndim, sizeof(int));
    int *i_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!o_idx || !i_idx) { free(o_idx); free(i_idx); return FB_STATUS_ALLOC_FAILED; }

    for (size_t fo = 0; fo < total; fo++) {
        _flat_to_multiidx(fo, ndim, out_shape, o_idx);
        /* inverse permutation: i_idx[perm[k]] = o_idx[k] */
        for (int k = 0; k < ndim; k++) i_idx[perm[k]] = o_idx[k];
        size_t fi = _multiidx_to_flat(i_idx, ndim, shape);
        output[fo] = input[fi];
    }
    free(o_idx); free(i_idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_permute_d(int ndim, const int *shape,
                                 const double *input, const int *perm,
                                 double *output) {
    if (!input || !output || !perm) return FB_STATUS_INVALID_ARG;
    int out_shape[64];
    for (int i = 0; i < ndim; i++) out_shape[i] = shape[perm[i]];
    size_t total = _tensor_total(ndim, shape);
    int *o_idx = (int*)calloc((size_t)ndim, sizeof(int));
    int *i_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!o_idx || !i_idx) { free(o_idx); free(i_idx); return FB_STATUS_ALLOC_FAILED; }
    for (size_t fo = 0; fo < total; fo++) {
        _flat_to_multiidx(fo, ndim, out_shape, o_idx);
        for (int k = 0; k < ndim; k++) i_idx[perm[k]] = o_idx[k];
        size_t fi = _multiidx_to_flat(i_idx, ndim, shape);
        output[fo] = input[fi];
    }
    free(o_idx); free(i_idx);
    return FB_STATUS_SUCCESS;
}

/* Swap two dimensions */
FBR_EXPORT fb_status_t fb_tensor_transpose(int ndim, const int *shape,
                                 const float *input, int dim1, int dim2,
                                 float *output) {
    if (!input || !output || dim1<0 || dim2<0 || dim1>=ndim || dim2>=ndim)
        return FB_STATUS_INVALID_ARG;
    int perm[64];
    for (int i = 0; i < ndim; i++) perm[i] = i;
    perm[dim1] = dim2; perm[dim2] = dim1;
    return fb_tensor_permute(ndim, shape, input, perm, output);
}

FBR_EXPORT fb_status_t fb_tensor_transpose_d(int ndim, const int *shape,
                                   const double *input, int dim1, int dim2,
                                   double *output) {
    if (!input || !output || dim1<0 || dim2<0 || dim1>=ndim || dim2>=ndim)
        return FB_STATUS_INVALID_ARG;
    int perm[64];
    for (int i = 0; i < ndim; i++) perm[i] = i;
    perm[dim1] = dim2; perm[dim2] = dim1;
    return fb_tensor_permute_d(ndim, shape, input, perm, output);
}

/* =========================================================================
 * 10.3 Reductions
 * ========================================================================= */

/*
 * Internal helper: reduce a tensor along a set of axes.
 * Supports sum, max, min, norm2.
 */
typedef enum { _REDUCE_SUM, _REDUCE_MAX, _REDUCE_MIN, _REDUCE_NORM2 } _reduce_op;

static fb_status_t _tensor_reduce_f(int ndim, const int *shape, const float *input,
                                     int n_axes, const int *axes, _reduce_op op,
                                     float *output) {
    /* Build output shape: set reduced axes to 1 */
    int out_shape[64];
    for (int i = 0; i < ndim; i++) out_shape[i] = shape[i];
    for (int a = 0; a < n_axes; a++) {
        if (axes[a] < 0 || axes[a] >= ndim) return FB_STATUS_INVALID_ARG;
        out_shape[axes[a]] = 1;
    }
    size_t total_out = _tensor_total(ndim, out_shape);
    size_t total_in  = _tensor_total(ndim, shape);

    /* Initialize output */
    float init = (op == _REDUCE_SUM || op == _REDUCE_NORM2) ? 0.0f :
                 (op == _REDUCE_MAX) ? -3.402823466e+38f : 3.402823466e+38f;
    for (size_t i = 0; i < total_out; i++) output[i] = init;

    int *in_idx  = (int*)calloc((size_t)ndim, sizeof(int));
    int *out_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!in_idx || !out_idx) { free(in_idx); free(out_idx); return FB_STATUS_ALLOC_FAILED; }

    for (size_t fi = 0; fi < total_in; fi++) {
        _flat_to_multiidx(fi, ndim, shape, in_idx);
        for (int i = 0; i < ndim; i++) out_idx[i] = in_idx[i];
        for (int a = 0; a < n_axes; a++) out_idx[axes[a]] = 0;
        size_t fo = _multiidx_to_flat(out_idx, ndim, out_shape);
        float v = input[fi];
        switch (op) {
            case _REDUCE_SUM:  output[fo] += v; break;
            case _REDUCE_MAX:  if (v > output[fo]) output[fo] = v; break;
            case _REDUCE_MIN:  if (v < output[fo]) output[fo] = v; break;
            case _REDUCE_NORM2: output[fo] += v * v; break;
        }
    }
    if (op == _REDUCE_NORM2) {
        for (size_t i = 0; i < total_out; i++) output[i] = sqrtf(output[i]);
    }
    free(in_idx); free(out_idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_reduce_sum(int ndim, const int *shape, const float *input,
                                  int n_axes, const int *axes, float *output) {
    if (!input || !output) return FB_STATUS_INVALID_ARG;
    return _tensor_reduce_f(ndim, shape, input, n_axes, axes, _REDUCE_SUM, output);
}

FBR_EXPORT fb_status_t fb_tensor_reduce_sum_d(int ndim, const int *shape, const double *input,
                                    int n_axes, const int *axes, double *output) {
    if (!input || !output) return FB_STATUS_INVALID_ARG;
    /* Build output */
    int out_shape[64];
    for (int i = 0; i < ndim; i++) out_shape[i] = shape[i];
    for (int a = 0; a < n_axes; a++) {
        if (axes[a] < 0 || axes[a] >= ndim) return FB_STATUS_INVALID_ARG;
        out_shape[axes[a]] = 1;
    }
    size_t total_out = _tensor_total(ndim, out_shape);
    size_t total_in  = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total_out; i++) output[i] = 0.0;
    int *in_idx = (int*)calloc((size_t)ndim, sizeof(int));
    int *out_idx = (int*)calloc((size_t)ndim, sizeof(int));
    if (!in_idx || !out_idx) { free(in_idx); free(out_idx); return FB_STATUS_ALLOC_FAILED; }
    for (size_t fi = 0; fi < total_in; fi++) {
        _flat_to_multiidx(fi, ndim, shape, in_idx);
        for (int i = 0; i < ndim; i++) out_idx[i] = in_idx[i];
        for (int a = 0; a < n_axes; a++) out_idx[axes[a]] = 0;
        output[_multiidx_to_flat(out_idx, ndim, out_shape)] += input[fi];
    }
    free(in_idx); free(out_idx);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_reduce_max(int ndim, const int *shape, const float *input,
                                  int n_axes, const int *axes, float *output) {
    if (!input || !output) return FB_STATUS_INVALID_ARG;
    return _tensor_reduce_f(ndim, shape, input, n_axes, axes, _REDUCE_MAX, output);
}

FBR_EXPORT fb_status_t fb_tensor_reduce_min(int ndim, const int *shape, const float *input,
                                  int n_axes, const int *axes, float *output) {
    if (!input || !output) return FB_STATUS_INVALID_ARG;
    return _tensor_reduce_f(ndim, shape, input, n_axes, axes, _REDUCE_MIN, output);
}

FBR_EXPORT fb_status_t fb_tensor_reduce_norm(int ndim, const int *shape, const float *input,
                                   int n_axes, const int *axes, float *output) {
    if (!input || !output) return FB_STATUS_INVALID_ARG;
    return _tensor_reduce_f(ndim, shape, input, n_axes, axes, _REDUCE_NORM2, output);
}

/* Unified reduce (used by higher-level aliases) */
FBR_EXPORT fb_status_t fb_reduce_unified(int ndim, const int *shape,
                               const float *input,
                               int n_axes, const int *axes,
                               int reduce_op,
                               float *output) {
    if (!input || !output) return FB_STATUS_INVALID_ARG;
    _reduce_op op;
    switch (reduce_op) {
        case 0: op = _REDUCE_SUM;   break;  /* FB_REDUCE_SUM  */
        case 3: op = _REDUCE_MAX;   break;  /* FB_REDUCE_MAX  */
        case 2: op = _REDUCE_MIN;   break;  /* FB_REDUCE_MIN  */
        case 7: op = _REDUCE_NORM2; break;  /* FB_REDUCE_NORM2 */
        default: op = _REDUCE_SUM;  break;
    }
    return _tensor_reduce_f(ndim, shape, input, n_axes, axes, op, output);
}

/* =========================================================================
 * 10.4 Element-wise ops
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_tensor_scale(int ndim, const int *shape, float alpha, float *A) {
    if (!A) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total; i++) A[i] *= alpha;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_scale_d(int ndim, const int *shape, double alpha, double *A) {
    if (!A) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total; i++) A[i] *= alpha;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_add(int ndim, const int *shape,
                           float alpha, const float *A,
                           float beta,  const float *B,
                           float *C) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total; i++) C[i] = alpha * A[i] + beta * B[i];
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_add_d(int ndim, const int *shape,
                              double alpha, const double *A,
                              double beta,  const double *B,
                              double *C) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    for (size_t i = 0; i < total; i++) C[i] = alpha * A[i] + beta * B[i];
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_copy(int ndim, const int *shape,
                            const float *src, float *dst) {
    if (!src || !dst) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    memcpy(dst, src, total * sizeof(float));
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_copy_d(int ndim, const int *shape,
                               const double *src, double *dst) {
    if (!src || !dst) return FB_STATUS_INVALID_ARG;
    size_t total = _tensor_total(ndim, shape);
    memcpy(dst, src, total * sizeof(double));
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 10.5 Reshape / View
 * ========================================================================= */

FBR_EXPORT fb_status_t fb_tensor_reshape(size_t total, const float *src, float *dst,
                               int ndim_out, const int *new_shape) {
    if (!src || !dst || !new_shape) return FB_STATUS_INVALID_ARG;
    size_t expected = _tensor_total(ndim_out, new_shape);
    if (expected != total) return FB_STATUS_INVALID_ARG;
    if (src != dst) memcpy(dst, src, total * sizeof(float));
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_tensor_view(size_t total, int ndim_out, const int *new_shape) {
    if (!new_shape) return FB_STATUS_INVALID_ARG;
    size_t expected = _tensor_total(ndim_out, new_shape);
    return (expected == total) ? FB_STATUS_SUCCESS : FB_STATUS_INVALID_ARG;
}

/* =========================================================================
 * Phase 8.4: Missing tensor operations — einsum, batched contract,
 *            transpose_scale, CP decomposition, Tucker decomposition
 * ========================================================================= */

/* -----------------------------------------------------------------------
 * CP Decomposition via Alternating Least Squares (ALS) — float
 *   T ≈ sum_{r=1}^R  a1_r ⊗ a2_r ⊗ ... ⊗ aN_r
 * Parameters:
 *   tensor   : input 3-D tensor (ndim must be 3 for this reference)
 *   shape    : {I, J, K}
 *   rank     : R (number of components)
 *   max_iter : ALS iterations
 *   tol      : convergence tolerance on Frobenius relative residual
 *   A[0..2]  : preallocated factor matrices: A[0] is I*R, A[1] J*R, A[2] K*R
 * ----------------------------------------------------------------------- */
FBR_EXPORT fb_status_t fb_tensor_cp_decomp(
    const float *tensor, const int *shape, int rank,
    int max_iter, float tol,
    float **factors)   /* factors[0..2] each R columns */
{
    if (!tensor || !shape || !factors || rank <= 0 || max_iter <= 0)
        return FB_STATUS_INVALID_ARG;
    /* Only 3-D supported in reference */
    int I = shape[0], J = shape[1], K = shape[2];
    float *A = factors[0], *B = factors[1], *C = factors[2];
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;

    /* Initialise factors with random-ish values */
    for (int i = 0; i < I * rank; i++) A[i] = (float)(i % 7 + 1) / 7.0f;
    for (int j = 0; j < J * rank; j++) B[j] = (float)(j % 5 + 1) / 5.0f;
    for (int k = 0; k < K * rank; k++) C[k] = (float)(k % 3 + 1) / 3.0f;

    float *gram   = (float *)malloc((size_t)(rank * rank) * sizeof(float));
    float *mttkrp = (float *)malloc((size_t)(I > J ? (I > K ? I : K) : (J > K ? J : K)) * (size_t)rank * sizeof(float));
    if (!gram || !mttkrp) { free(gram); free(mttkrp); return FB_STATUS_ALLOC_FAILED; }

    for (int iter = 0; iter < max_iter; iter++) {
        /* ----- Update A (mode-1 factor, shape I x R) -----
         * MTTKRP: A_new = T_{(1)} * (C khatri-rao B)
         * T_{(1)} unfolding: T[i,j,k] = T_{(1)}[i, j + J*k]
         * grad = T_{(1)} * (C☉B) uses Khatri-Rao product (col-wise Kronecker) */
        for (int i = 0; i < I * rank; i++) mttkrp[i] = 0.0f;
        for (int i = 0; i < I; i++)
            for (int j = 0; j < J; j++)
                for (int k = 0; k < K; k++) {
                    float t = tensor[i * J * K + j * K + k];
                    for (int r = 0; r < rank; r++)
                        mttkrp[i * rank + r] += t * B[j * rank + r] * C[k * rank + r];
                }
        /* gram = (B^T B) * (C^T C) element-wise */
        for (int r1 = 0; r1 < rank; r1++)
            for (int r2 = 0; r2 < rank; r2++) {
                float vb = 0.0f, vc = 0.0f;
                for (int j = 0; j < J; j++) vb += B[j * rank + r1] * B[j * rank + r2];
                for (int k = 0; k < K; k++) vc += C[k * rank + r1] * C[k * rank + r2];
                gram[r1 * rank + r2] = vb * vc;
            }
        /* Solve A * gram = mttkrp  (gram is R x R, positive semi-definite)
         * Simple: A[i] = mttkrp[i] * pinv(gram) via Gauss elimination */
        /* Add ridge for numerical stability */
        for (int r = 0; r < rank; r++) gram[r * rank + r] += 1e-6f;
        /* Forward elimination */
        for (int pivot = 0; pivot < rank; pivot++) {
            float pv = gram[pivot * rank + pivot];
            if (fabsf(pv) < 1e-12f) continue;
            for (int row = pivot + 1; row < rank; row++) {
                float factor_r = gram[row * rank + pivot] / pv;
                for (int col = pivot; col < rank; col++)
                    gram[row * rank + col] -= factor_r * gram[pivot * rank + col];
                for (int i = 0; i < I; i++)
                    mttkrp[i * rank + row] -= factor_r * mttkrp[i * rank + pivot];
            }
        }
        /* Back substitution */
        for (int i = 0; i < I; i++)
            for (int pivot = rank - 1; pivot >= 0; pivot--) {
                float v = mttkrp[i * rank + pivot];
                for (int col = pivot + 1; col < rank; col++)
                    v -= gram[pivot * rank + col] * A[i * rank + col];
                A[i * rank + pivot] = v / (gram[pivot * rank + pivot] + 1e-12f);
            }

        /* ----- Update B mode-2 similarly -----*/
        for (int j = 0; j < J * rank; j++) mttkrp[j] = 0.0f;
        for (int i = 0; i < I; i++)
            for (int j = 0; j < J; j++)
                for (int k = 0; k < K; k++) {
                    float t = tensor[i * J * K + j * K + k];
                    for (int r = 0; r < rank; r++)
                        mttkrp[j * rank + r] += t * A[i * rank + r] * C[k * rank + r];
                }
        for (int r1 = 0; r1 < rank; r1++)
            for (int r2 = 0; r2 < rank; r2++) {
                float va = 0.0f, vc = 0.0f;
                for (int i = 0; i < I; i++) va += A[i * rank + r1] * A[i * rank + r2];
                for (int k = 0; k < K; k++) vc += C[k * rank + r1] * C[k * rank + r2];
                gram[r1 * rank + r2] = va * vc;
            }
        for (int r = 0; r < rank; r++) gram[r * rank + r] += 1e-6f;
        for (int pivot = 0; pivot < rank; pivot++) {
            float pv = gram[pivot * rank + pivot];
            if (fabsf(pv) < 1e-12f) continue;
            for (int row = pivot + 1; row < rank; row++) {
                float f2 = gram[row * rank + pivot] / pv;
                for (int col = pivot; col < rank; col++)
                    gram[row * rank + col] -= f2 * gram[pivot * rank + col];
                for (int j = 0; j < J; j++)
                    mttkrp[j * rank + row] -= f2 * mttkrp[j * rank + pivot];
            }
        }
        for (int j = 0; j < J; j++)
            for (int pivot = rank - 1; pivot >= 0; pivot--) {
                float v = mttkrp[j * rank + pivot];
                for (int col = pivot + 1; col < rank; col++)
                    v -= gram[pivot * rank + col] * B[j * rank + col];
                B[j * rank + pivot] = v / (gram[pivot * rank + pivot] + 1e-12f);
            }

        /* ----- Update C mode-3 -----*/
        for (int k = 0; k < K * rank; k++) mttkrp[k] = 0.0f;
        for (int i = 0; i < I; i++)
            for (int j = 0; j < J; j++)
                for (int k = 0; k < K; k++) {
                    float t = tensor[i * J * K + j * K + k];
                    for (int r = 0; r < rank; r++)
                        mttkrp[k * rank + r] += t * A[i * rank + r] * B[j * rank + r];
                }
        for (int r1 = 0; r1 < rank; r1++)
            for (int r2 = 0; r2 < rank; r2++) {
                float va = 0.0f, vb2 = 0.0f;
                for (int i = 0; i < I; i++) va += A[i * rank + r1] * A[i * rank + r2];
                for (int j = 0; j < J; j++) vb2 += B[j * rank + r1] * B[j * rank + r2];
                gram[r1 * rank + r2] = va * vb2;
            }
        for (int r = 0; r < rank; r++) gram[r * rank + r] += 1e-6f;
        for (int pivot = 0; pivot < rank; pivot++) {
            float pv = gram[pivot * rank + pivot];
            if (fabsf(pv) < 1e-12f) continue;
            for (int row = pivot + 1; row < rank; row++) {
                float f3 = gram[row * rank + pivot] / pv;
                for (int col = pivot; col < rank; col++)
                    gram[row * rank + col] -= f3 * gram[pivot * rank + col];
                for (int k = 0; k < K; k++)
                    mttkrp[k * rank + row] -= f3 * mttkrp[k * rank + pivot];
            }
        }
        for (int k = 0; k < K; k++)
            for (int pivot = rank - 1; pivot >= 0; pivot--) {
                float v = mttkrp[k * rank + pivot];
                for (int col = pivot + 1; col < rank; col++)
                    v -= gram[pivot * rank + col] * C[k * rank + col];
                C[k * rank + pivot] = v / (gram[pivot * rank + pivot] + 1e-12f);
            }

        /* Convergence: compute relative residual ||T - T_approx||_F / ||T||_F */
        if (tol > 0.0f && iter % 5 == 4) {
            float res = 0.0f, nrm = 0.0f;
            for (int i = 0; i < I; i++)
                for (int j = 0; j < J; j++)
                    for (int k = 0; k < K; k++) {
                        float approx = 0.0f;
                        for (int r = 0; r < rank; r++)
                            approx += A[i * rank + r] * B[j * rank + r] * C[k * rank + r];
                        float diff = tensor[i * J * K + j * K + k] - approx;
                        res += diff * diff;
                        nrm += tensor[i * J * K + j * K + k] * tensor[i * J * K + j * K + k];
                    }
            if (nrm > 0.0f && sqrtf(res / nrm) < tol) break;
        }
    }
    free(gram); free(mttkrp);
    return FB_STATUS_SUCCESS;
}

/* CP decomposition — double precision */
FBR_EXPORT fb_status_t fb_tensor_cp_decomp_d(
    const double *tensor, const int *shape, int rank,
    int max_iter, double tol,
    double **factors)
{
    if (!tensor || !shape || !factors || rank <= 0 || max_iter <= 0)
        return FB_STATUS_INVALID_ARG;
    int I = shape[0], J = shape[1], K = shape[2];
    size_t sz = (size_t)(I * J * K);
    float *ft = (float *)malloc(sz * sizeof(float));
    float *fA = (float *)malloc((size_t)(I * rank) * sizeof(float));
    float *fB = (float *)malloc((size_t)(J * rank) * sizeof(float));
    float *fC = (float *)malloc((size_t)(K * rank) * sizeof(float));
    if (!ft || !fA || !fB || !fC) {
        free(ft); free(fA); free(fB); free(fC); return FB_STATUS_ALLOC_FAILED;
    }
    for (size_t i = 0; i < sz; i++) ft[i] = (float)tensor[i];
    float *fac[3] = {fA, fB, fC};
    fb_status_t st = fb_tensor_cp_decomp(ft, shape, rank, max_iter, (float)tol, fac);
    if (st == FB_STATUS_SUCCESS) {
        for (int i = 0; i < I * rank; i++) factors[0][i] = fA[i];
        for (int j = 0; j < J * rank; j++) factors[1][j] = fB[j];
        for (int k = 0; k < K * rank; k++) factors[2][k] = fC[k];
    }
    free(ft); free(fA); free(fB); free(fC);
    return st;
}

/* -----------------------------------------------------------------------
 * Tucker Decomposition via HOSVD (Higher-Order SVD) — float, 3-D
 *   T ≈ G ×1 U1 ×2 U2 ×3 U3
 * Simple HOSVD: unfold along each mode, compute top-r SVD via power iteration
 * Parameters:
 *   tensor    : I×J×K input
 *   shape     : {I, J, K}
 *   ranks     : {R1, R2, R3}  target Tucker ranks
 *   core      : output, R1×R2×R3 core tensor (preallocated)
 *   factors   : factors[d] of shape (shape[d] x ranks[d]) (preallocated)
 * ----------------------------------------------------------------------- */
static void _power_iter_svd(const float *M, int nrows, int ncols, int k,
                              float *U, float *S_ignored) {
    /* Approximate top-k left singular vectors of M (nrows x ncols) via
     * k-step power iteration: w <- (M M^T)^t w */
    (void)S_ignored;
    for (int r = 0; r < k; r++) {
        /* Initialise with e_r (standard basis) */
        float *u = U + r * nrows;
        for (int i = 0; i < nrows; i++) u[i] = (i == r) ? 1.0f : 0.0f;
        /* Power iteration: u <- (M M^T) u, normalise */
        float *tmp = (float *)calloc((size_t)nrows, sizeof(float));
        if (!tmp) return;
        for (int it = 0; it < 20; it++) {
            /* v = M^T u */
            float *v = (float *)calloc((size_t)ncols, sizeof(float));
            if (!v) { free(tmp); return; }
            for (int i = 0; i < nrows; i++)
                for (int j = 0; j < ncols; j++) v[j] += M[i * ncols + j] * u[i];
            /* u2 = M v */
            for (int i = 0; i < nrows; i++) { tmp[i] = 0.0f; for (int j = 0; j < ncols; j++) tmp[i] += M[i * ncols + j] * v[j]; }
            /* Gram-Schmidt orthogonalise against previous vectors */
            for (int pr = 0; pr < r; pr++) {
                float dot = 0.0f;
                for (int i = 0; i < nrows; i++) dot += tmp[i] * U[pr * nrows + i];
                for (int i = 0; i < nrows; i++) tmp[i] -= dot * U[pr * nrows + i];
            }
            float nrm = 0.0f;
            for (int i = 0; i < nrows; i++) nrm += tmp[i] * tmp[i];
            nrm = sqrtf(nrm); if (nrm < 1e-12f) nrm = 1.0f;
            for (int i = 0; i < nrows; i++) u[i] = tmp[i] / nrm;
            free(v);
        }
        free(tmp);
    }
}

FBR_EXPORT fb_status_t fb_tensor_tucker_decomp(
    const float *tensor, const int *shape, const int *ranks,
    float *core, float **factors)
{
    if (!tensor || !shape || !ranks || !core || !factors)
        return FB_STATUS_INVALID_ARG;
    int I = shape[0], J = shape[1], K = shape[2];
    int R1 = ranks[0], R2 = ranks[1], R3 = ranks[2];
    if (!factors[0] || !factors[1] || !factors[2]) return FB_STATUS_INVALID_ARG;
    if (R1 <= 0 || R2 <= 0 || R3 <= 0) return FB_STATUS_INVALID_ARG;

    /* --- Mode-1 unfolding: T_{(1)} is I x (J*K) --- */
    float *U1 = (float *)calloc((size_t)(R1 * I), sizeof(float));  /* R1 x I */
    if (!U1) return FB_STATUS_ALLOC_FAILED;
    _power_iter_svd(tensor, I, J * K, R1, U1, NULL);
    for (int i = 0; i < I; i++)
        for (int r = 0; r < R1; r++)
            factors[0][i * R1 + r] = U1[r * I + i];  /* transpose */

    /* --- Mode-2 unfolding: T_{(2)} is J x (I*K) --- */
    float *M2 = (float *)malloc((size_t)(J * I * K) * sizeof(float));
    float *U2 = (float *)calloc((size_t)(R2 * J), sizeof(float));
    if (!M2 || !U2) { free(U1); free(M2); free(U2); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < I; i++)
        for (int j = 0; j < J; j++)
            for (int k = 0; k < K; k++)
                M2[j * I * K + i * K + k] = tensor[i * J * K + j * K + k];
    _power_iter_svd(M2, J, I * K, R2, U2, NULL);
    for (int j = 0; j < J; j++)
        for (int r = 0; r < R2; r++)
            factors[1][j * R2 + r] = U2[r * J + j];
    free(M2); free(U2);

    /* --- Mode-3 unfolding: T_{(3)} is K x (I*J) --- */
    float *M3 = (float *)malloc((size_t)(K * I * J) * sizeof(float));
    float *U3 = (float *)calloc((size_t)(R3 * K), sizeof(float));
    if (!M3 || !U3) { free(U1); free(M3); free(U3); return FB_STATUS_ALLOC_FAILED; }
    for (int i = 0; i < I; i++)
        for (int j = 0; j < J; j++)
            for (int k = 0; k < K; k++)
                M3[k * I * J + i * J + j] = tensor[i * J * K + j * K + k];
    _power_iter_svd(M3, K, I * J, R3, U3, NULL);
    for (int k = 0; k < K; k++)
        for (int r = 0; r < R3; r++)
            factors[2][k * R3 + r] = U3[r * K + k];
    free(M3); free(U3);

    /* --- Compute core: G = T ×1 U1^T ×2 U2^T ×3 U3^T --- */
    /* G[r1,r2,r3] = sum_{i,j,k} T[i,j,k] * U1[i,r1] * U2[j,r2] * U3[k,r3] */
    float *U1F = factors[0], *U2F = factors[1], *U3F = factors[2];
    for (int r1 = 0; r1 < R1; r1++)
        for (int r2 = 0; r2 < R2; r2++)
            for (int r3 = 0; r3 < R3; r3++) {
                float s = 0.0f;
                for (int i = 0; i < I; i++)
                    for (int j = 0; j < J; j++)
                        for (int k = 0; k < K; k++)
                            s += tensor[i * J * K + j * K + k]
                               * U1F[i * R1 + r1] * U2F[j * R2 + r2] * U3F[k * R3 + r3];
                core[r1 * R2 * R3 + r2 * R3 + r3] = s;
            }
    free(U1);
    return FB_STATUS_SUCCESS;
}

/* Tucker decomposition — double precision */
FBR_EXPORT fb_status_t fb_tensor_tucker_decomp_d(
    const double *tensor, const int *shape, const int *ranks,
    double *core, double **factors)
{
    if (!tensor || !shape || !ranks || !core || !factors)
        return FB_STATUS_INVALID_ARG;
    int I = shape[0], J = shape[1], K = shape[2];
    int R1 = ranks[0], R2 = ranks[1], R3 = ranks[2];
    size_t sz = (size_t)(I * J * K);
    float *ft = (float *)malloc(sz * sizeof(float));
    float *fc = (float *)malloc((size_t)(R1 * R2 * R3) * sizeof(float));
    float *fA = (float *)malloc((size_t)(I * R1) * sizeof(float));
    float *fB = (float *)malloc((size_t)(J * R2) * sizeof(float));
    float *fC = (float *)malloc((size_t)(K * R3) * sizeof(float));
    if (!ft || !fc || !fA || !fB || !fC) {
        free(ft); free(fc); free(fA); free(fB); free(fC);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (size_t i = 0; i < sz; i++) ft[i] = (float)tensor[i];
    float *fac[3] = {fA, fB, fC};
    fb_status_t st = fb_tensor_tucker_decomp(ft, shape, ranks, fc, fac);
    if (st == FB_STATUS_SUCCESS) {
        for (int i = 0; i < R1 * R2 * R3; i++) core[i] = fc[i];
        for (int i = 0; i < I * R1; i++) factors[0][i] = fA[i];
        for (int j = 0; j < J * R2; j++) factors[1][j] = fB[j];
        for (int k = 0; k < K * R3; k++) factors[2][k] = fC[k];
    }
    free(ft); free(fc); free(fA); free(fB); free(fC);
    return st;
}
