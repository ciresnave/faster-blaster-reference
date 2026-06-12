/*
 * sparse_ops.c — SpMV, SpMM, SpSV, SpSM, iterative solvers (CG/BiCGSTAB/GMRES)
 *
 * All operations are on the internal CSR representation produced by sparse_mat.c.
 */
#include "fb_sparse.h"
#include <stdlib.h>
#include <string.h>

/* Internal struct (replicate layout — same TU would share header in production) */
typedef enum { FB_DTYPE_S, FB_DTYPE_D, FB_DTYPE_C, FB_DTYPE_Z } fb_dtype_t;
struct fb_sparse_mat {
    int rows, cols, nnz;
    fb_dtype_t dtype;
    int *row_ptr;
    int *col_ind;
    union {
        float *vs;
        double *vd;
        float _Complex *vc;
        double _Complex *vz;
    } val;
    int owns_data;
};

/* =========================================================================
 * SpMV helpers (CSR y := alpha*A*x + beta*y)
 * ========================================================================= */
#define CSR_SPMV_S(ALPHA, X, BETA, Y, OP_A)                                                                            \
    do {                                                                                                               \
        int rows = mat->rows;                                                                                          \
        for (int r = 0; r < rows; ++r) {                                                                               \
            float acc = 0.0f;                                                                                          \
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)                                                \
                acc += mat->val.vs[p] * (X)[mat->col_ind[p]];                                                          \
            (Y)[r] = (ALPHA) * acc + (BETA) * (Y)[r];                                                                  \
        }                                                                                                              \
    } while (0)

FBR_EXPORT fb_status_t fb_sparse_s_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, float alpha, const float *x, float beta,
                           float *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_S)
        return FB_STATUS_INVALID_ARG;
    if (op != FB_SPARSE_NON_TRANSPOSE) {
        /* Transpose SpMV: iterate over cols */
        int cols = mat->cols;
        for (int c = 0; c < cols; ++c)
            y[c] *= beta;
        for (int r = 0; r < mat->rows; ++r)
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                y[mat->col_ind[p]] += alpha * mat->val.vs[p] * x[r];
        return FB_STATUS_SUCCESS;
    }
    for (int r = 0; r < mat->rows; ++r) {
        float acc = 0.0f;
        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
            acc += mat->val.vs[p] * x[mat->col_ind[p]];
        y[r] = alpha * acc + beta * y[r];
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, double alpha, const double *x, double beta,
                           double *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_D)
        return FB_STATUS_INVALID_ARG;
    if (op != FB_SPARSE_NON_TRANSPOSE) {
        for (int c = 0; c < mat->cols; ++c)
            y[c] *= beta;
        for (int r = 0; r < mat->rows; ++r)
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                y[mat->col_ind[p]] += alpha * mat->val.vd[p] * x[r];
        return FB_STATUS_SUCCESS;
    }
    for (int r = 0; r < mat->rows; ++r) {
        double acc = 0.0;
        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
            acc += mat->val.vd[p] * x[mat->col_ind[p]];
        y[r] = alpha * acc + beta * y[r];
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_c_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, float _Complex alpha,
                           const float _Complex *x, float _Complex beta, float _Complex *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_C)
        return FB_STATUS_INVALID_ARG;
    int rows = mat->rows;
    if (op == FB_SPARSE_CONJUGATE_TRANSPOSE) {
        for (int c = 0; c < mat->cols; ++c)
            y[c] *= beta;
        for (int r = 0; r < rows; ++r)
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                y[mat->col_ind[p]] += alpha * conjf(mat->val.vc[p]) * x[r];
        return FB_STATUS_SUCCESS;
    }
    if (op == FB_SPARSE_TRANSPOSE) {
        for (int c = 0; c < mat->cols; ++c)
            y[c] *= beta;
        for (int r = 0; r < rows; ++r)
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                y[mat->col_ind[p]] += alpha * mat->val.vc[p] * x[r];
        return FB_STATUS_SUCCESS;
    }
    for (int r = 0; r < rows; ++r) {
        float _Complex acc = 0.0f;
        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
            acc += mat->val.vc[p] * x[mat->col_ind[p]];
        y[r] = alpha * acc + beta * y[r];
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_mv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, double _Complex alpha,
                           const double _Complex *x, double _Complex beta, double _Complex *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_Z)
        return FB_STATUS_INVALID_ARG;
    if (op == FB_SPARSE_CONJUGATE_TRANSPOSE) {
        for (int c = 0; c < mat->cols; ++c)
            y[c] *= beta;
        for (int r = 0; r < mat->rows; ++r)
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                y[mat->col_ind[p]] += alpha * conj(mat->val.vz[p]) * x[r];
        return FB_STATUS_SUCCESS;
    }
    if (op == FB_SPARSE_TRANSPOSE) {
        for (int c = 0; c < mat->cols; ++c)
            y[c] *= beta;
        for (int r = 0; r < mat->rows; ++r)
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                y[mat->col_ind[p]] += alpha * mat->val.vz[p] * x[r];
        return FB_STATUS_SUCCESS;
    }
    for (int r = 0; r < mat->rows; ++r) {
        double _Complex acc = 0.0;
        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
            acc += mat->val.vz[p] * x[mat->col_ind[p]];
        y[r] = alpha * acc + beta * y[r];
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * SpMM — col-by-col SpMV
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, float alpha, const float *B,
                           int ldB, float beta, float *C, int ldC) {
    if (!mat || !B || !C)
        return FB_STATUS_INVALID_ARG;
    int out_rows = (op == FB_SPARSE_NON_TRANSPOSE) ? mat->rows : mat->cols;
    float *col_y = (float *)malloc(out_rows * sizeof(float));
    if (!col_y)
        return FB_STATUS_ALLOC_FAILED;
    for (int j = 0; j < n_cols; ++j) {
        /* extract col j of B */
        const float *bj = B + j;
        float *cj = C + j;
        /* SpMV with col-major slice */
        for (int r = 0; r < out_rows; ++r)
            col_y[r] = 0.0f;
        if (op == FB_SPARSE_NON_TRANSPOSE) {
            for (int r = 0; r < mat->rows; ++r) {
                float acc = 0.0f;
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                    acc += mat->val.vs[p] * bj[mat->col_ind[p] * ldB];
                cj[r * ldC] = alpha * acc + beta * cj[r * ldC];
            }
        } else {
            for (int r = 0; r < mat->rows; ++r)
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                    col_y[mat->col_ind[p]] += alpha * mat->val.vs[p] * bj[r * ldB];
            for (int c = 0; c < mat->cols; ++c)
                cj[c * ldC] = col_y[c] + beta * cj[c * ldC];
        }
    }
    free(col_y);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, double alpha, const double *B,
                           int ldB, double beta, double *C, int ldC) {
    if (!mat || !B || !C)
        return FB_STATUS_INVALID_ARG;
    int out_rows = (op == FB_SPARSE_NON_TRANSPOSE) ? mat->rows : mat->cols;
    double *cy = (double *)calloc(out_rows, sizeof(double));
    if (!cy)
        return FB_STATUS_ALLOC_FAILED;
    for (int j = 0; j < n_cols; ++j) {
        if (op == FB_SPARSE_NON_TRANSPOSE) {
            for (int r = 0; r < mat->rows; ++r) {
                double acc = 0.0;
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                    acc += mat->val.vd[p] * B[mat->col_ind[p] * ldB + j];
                C[r * ldC + j] = alpha * acc + beta * C[r * ldC + j];
            }
        } else {
            memset(cy, 0, out_rows * sizeof(double));
            for (int r = 0; r < mat->rows; ++r)
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p)
                    cy[mat->col_ind[p]] += mat->val.vd[p] * B[r * ldB + j];
            for (int c = 0; c < mat->cols; ++c)
                C[c * ldC + j] = alpha * cy[c] + beta * C[c * ldC + j];
        }
    }
    free(cy);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_c_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, float _Complex alpha,
                           const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC) {
    if (!mat || !B || !C) return FB_STATUS_INVALID_ARG;
    int out_rows = (op == FB_SPARSE_NON_TRANSPOSE) ? mat->rows : mat->cols;
    float _Complex *col_y = (float _Complex *)malloc((size_t)out_rows * sizeof(float _Complex));
    if (!col_y) return FB_STATUS_ALLOC_FAILED;
    for (int j = 0; j < n_cols; j++) {
        for (int r = 0; r < out_rows; r++) col_y[r] = 0.0f;
        const float _Complex *Bj = B + j;  /* col-major: stride ldB */
        float _Complex *Cj = C + j;
        /* Accumulate col j: SpMV with col-major input slice */
        if (op == FB_SPARSE_NON_TRANSPOSE) {
            for (int r = 0; r < mat->rows; r++) {
                float _Complex acc = 0.0f;
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++)
                    acc += mat->val.vc[p] * Bj[mat->col_ind[p] * ldB];
                Cj[r * ldC] = alpha * acc + beta * Cj[r * ldC];
            }
        } else {
            for (int r = 0; r < mat->cols; r++) Cj[r * ldC] *= beta;
            for (int r = 0; r < mat->rows; r++) {
                float _Complex xr = Bj[r * ldB];
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                    float _Complex av = (op == FB_SPARSE_CONJUGATE_TRANSPOSE) ?
                        conjf(mat->val.vc[p]) : mat->val.vc[p];
                    Cj[mat->col_ind[p] * ldC] += alpha * av * xr;
                }
            }
        }
    }
    free(col_y);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_mm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, double _Complex alpha,
                           const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC) {
    if (!mat || !B || !C) return FB_STATUS_INVALID_ARG;
    for (int j = 0; j < n_cols; j++) {
        const double _Complex *Bj = B + j;
        double _Complex *Cj = C + j;
        if (op == FB_SPARSE_NON_TRANSPOSE) {
            for (int r = 0; r < mat->rows; r++) {
                double _Complex acc = 0.0;
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++)
                    acc += mat->val.vz[p] * Bj[mat->col_ind[p] * ldB];
                Cj[r * ldC] = alpha * acc + beta * Cj[r * ldC];
            }
        } else {
            for (int r = 0; r < mat->cols; r++) Cj[r * ldC] *= beta;
            for (int r = 0; r < mat->rows; r++) {
                double _Complex xr = Bj[r * ldB];
                for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                    double _Complex av = (op == FB_SPARSE_CONJUGATE_TRANSPOSE) ?
                        conj(mat->val.vz[p]) : mat->val.vz[p];
                    Cj[mat->col_ind[p] * ldC] += alpha * av * xr;
                }
            }
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * SpSV — sparse triangular solve op(A)*x = alpha*y
 * Forward (lower) or backward (upper) substitution via CSR row iteration.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, float alpha, const float *y, float *x) {
    if (!mat || !y || !x || mat->dtype != FB_DTYPE_S) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    /* Copy rhs * alpha */
    for (int i = 0; i < n; ++i)
        x[i] = alpha * y[i];
    if (op != FB_SPARSE_NON_TRANSPOSE) {
        if (fill == FB_SPARSE_FILL_LOWER) {
            for (int r = n - 1; r >= 0; --r) {
                float acc = x[r];
                float dv = 1.0f;
                for (int ii = r + 1; ii < n; ++ii) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            acc -= mat->val.vs[p] * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            dv = mat->val.vs[p];
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        } else {
            for (int r = 0; r < n; ++r) {
                float acc = x[r];
                float dv = 1.0f;
                for (int ii = 0; ii < r; ++ii) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            acc -= mat->val.vs[p] * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            dv = mat->val.vs[p];
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        }
        return FB_STATUS_SUCCESS;
    }
    if (fill == FB_SPARSE_FILL_LOWER) {
        /* Forward substitution */
        for (int r = 0; r < n; ++r) {
            float diag_val = 1.0f;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                int c = mat->col_ind[p];
                if (c < r)
                    x[r] -= mat->val.vs[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT)
                    diag_val = mat->val.vs[p];
            }
            x[r] /= diag_val;
        }
    } else {
        /* Backward substitution */
        for (int r = n - 1; r >= 0; --r) {
            float diag_val = 1.0f;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                int c = mat->col_ind[p];
                if (c > r)
                    x[r] -= mat->val.vs[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT)
                    diag_val = mat->val.vs[p];
            }
            x[r] /= diag_val;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, double alpha, const double *y, double *x) {
    if (!mat || !y || !x || mat->dtype != FB_DTYPE_D) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int i = 0; i < n; ++i)
        x[i] = alpha * y[i];
    if (op != FB_SPARSE_NON_TRANSPOSE) {
        if (fill == FB_SPARSE_FILL_LOWER) {
            for (int r = n - 1; r >= 0; --r) {
                double acc = x[r];
                double dv = 1.0;
                for (int ii = r + 1; ii < n; ++ii) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            acc -= mat->val.vd[p] * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            dv = mat->val.vd[p];
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        } else {
            for (int r = 0; r < n; ++r) {
                double acc = x[r];
                double dv = 1.0;
                for (int ii = 0; ii < r; ++ii) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            acc -= mat->val.vd[p] * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                        if (mat->col_ind[p] == r) {
                            dv = mat->val.vd[p];
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        }
        return FB_STATUS_SUCCESS;
    }
    if (fill == FB_SPARSE_FILL_LOWER) {
        for (int r = 0; r < n; ++r) {
            double dv = 1.0;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                int c = mat->col_ind[p];
                if (c < r)
                    x[r] -= mat->val.vd[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT)
                    dv = mat->val.vd[p];
            }
            x[r] /= dv;
        }
    } else {
        for (int r = n - 1; r >= 0; --r) {
            double dv = 1.0;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; ++p) {
                int c = mat->col_ind[p];
                if (c > r)
                    x[r] -= mat->val.vd[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT)
                    dv = mat->val.vd[p];
            }
            x[r] /= dv;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_c_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, float _Complex alpha, const float _Complex *y,
                           float _Complex *x) {
    if (!mat || !y || !x || mat->dtype != FB_DTYPE_C) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int i = 0; i < n; i++) x[i] = alpha * y[i];
    if (op != FB_SPARSE_NON_TRANSPOSE) {
        int do_conj = (op == FB_SPARSE_CONJUGATE_TRANSPOSE);
        if (fill == FB_SPARSE_FILL_LOWER) {
            for (int r = n - 1; r >= 0; r--) {
                float _Complex acc = x[r];
                float _Complex dv = 1.0f;
                for (int ii = r + 1; ii < n; ii++) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            float _Complex v = mat->val.vc[p];
                            acc -= (do_conj ? conjf(v) : v) * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            float _Complex d = mat->val.vc[p];
                            dv = do_conj ? conjf(d) : d;
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        } else {
            for (int r = 0; r < n; r++) {
                float _Complex acc = x[r];
                float _Complex dv = 1.0f;
                for (int ii = 0; ii < r; ii++) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            float _Complex v = mat->val.vc[p];
                            acc -= (do_conj ? conjf(v) : v) * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            float _Complex d = mat->val.vc[p];
                            dv = do_conj ? conjf(d) : d;
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        }
        return FB_STATUS_SUCCESS;
    }
    if (fill == FB_SPARSE_FILL_LOWER) {
        for (int r = 0; r < n; r++) {
            float _Complex dv = 1.0f;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                int c = mat->col_ind[p];
                if (c < r) x[r] -= mat->val.vc[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vc[p];
            }
            x[r] /= dv;
        }
    } else {
        for (int r = n-1; r >= 0; r--) {
            float _Complex dv = 1.0f;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                int c = mat->col_ind[p];
                if (c > r) x[r] -= mat->val.vc[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vc[p];
            }
            x[r] /= dv;
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_sv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, double _Complex alpha, const double _Complex *y,
                           double _Complex *x) {
    if (!mat || !y || !x || mat->dtype != FB_DTYPE_Z) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int i = 0; i < n; i++) x[i] = alpha * y[i];
    if (op != FB_SPARSE_NON_TRANSPOSE) {
        int do_conj = (op == FB_SPARSE_CONJUGATE_TRANSPOSE);
        if (fill == FB_SPARSE_FILL_LOWER) {
            for (int r = n - 1; r >= 0; r--) {
                double _Complex acc = x[r];
                double _Complex dv = 1.0;
                for (int ii = r + 1; ii < n; ii++) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            double _Complex v = mat->val.vz[p];
                            acc -= (do_conj ? conj(v) : v) * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            double _Complex d = mat->val.vz[p];
                            dv = do_conj ? conj(d) : d;
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        } else {
            for (int r = 0; r < n; r++) {
                double _Complex acc = x[r];
                double _Complex dv = 1.0;
                for (int ii = 0; ii < r; ii++) {
                    for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            double _Complex v = mat->val.vz[p];
                            acc -= (do_conj ? conj(v) : v) * x[ii];
                            break;
                        }
                    }
                }
                if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r + 1]; p++) {
                        if (mat->col_ind[p] == r) {
                            double _Complex d = mat->val.vz[p];
                            dv = do_conj ? conj(d) : d;
                            break;
                        }
                    }
                }
                x[r] = acc / dv;
            }
        }
        return FB_STATUS_SUCCESS;
    }
    if (fill == FB_SPARSE_FILL_LOWER) {
        for (int r = 0; r < n; r++) {
            double _Complex dv = 1.0;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                int c = mat->col_ind[p];
                if (c < r) x[r] -= mat->val.vz[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vz[p];
            }
            x[r] /= dv;
        }
    } else {
        for (int r = n-1; r >= 0; r--) {
            double _Complex dv = 1.0;
            for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                int c = mat->col_ind[p];
                if (c > r) x[r] -= mat->val.vz[p] * x[c];
                else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vz[p];
            }
            x[r] /= dv;
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * SpSM — sparse triangular matrix-matrix solve (col-by-col SpSV)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_sm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, float alpha, const float *B, int ldB, float *X,
                           int ldX) {
    int n;

    if (!mat || !B || !X || mat->dtype != FB_DTYPE_S)
        return FB_STATUS_INVALID_ARG;
    n = mat->rows;
    if (mat->cols != n || n_cols < 0 || ldB < n || ldX < n)
        return FB_STATUS_INVALID_ARG;

    for (int j = 0; j < n_cols; ++j) {
        float *xcol = X + j * ldX;
        const float *bcol = B + j * ldB;
        fb_status_t st = fb_sparse_s_sv(mat, op, fill, diag, alpha, bcol, xcol);
        if (st != FB_STATUS_SUCCESS)
            return st;
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_sm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                           fb_sparse_diag_type_t diag, int n_cols, double alpha, const double *B, int ldB, double *X,
                           int ldX) {
    int n;

    if (!mat || !B || !X || mat->dtype != FB_DTYPE_D)
        return FB_STATUS_INVALID_ARG;
    n = mat->rows;
    if (mat->cols != n || n_cols < 0 || ldB < n || ldX < n)
        return FB_STATUS_INVALID_ARG;

    for (int j = 0; j < n_cols; ++j) {
        double *xcol = X + j * ldX;
        const double *bcol = B + j * ldB;
        fb_status_t st = fb_sparse_d_sv(mat, op, fill, diag, alpha, bcol, xcol);
        if (st != FB_STATUS_SUCCESS)
            return st;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Iterative Solvers — built on fb_sparse_{s,d}_mv
 * =========================================================================
 * CG: for symmetric positive-definite systems
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_cg_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol, int *iters_out,
                           float *resid_out) {
    if (!A || !x || !b || n <= 0)
        return FB_STATUS_INVALID_ARG;
    float *r = (float *)malloc(3 * n * sizeof(float));
    if (!r)
        return FB_STATUS_ALLOC_FAILED;
    float *p = r + n;
    float *Ap = r + 2 * n;

    /* r = b - A*x */
    float zero = 0.0f, one = 1.0f, neg_one = -1.0f;
    memcpy(r, b, n * sizeof(float));
    /* Ap = A*x (beta=0 to NOT add to Ap) */
    memset(Ap, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, Ap);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - Ap[i];
    memcpy(p, r, n * sizeof(float));

    double rr = 0.0;
    for (int i = 0; i < n; ++i)
        rr += (double)r[i] * r[i];

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        float tol2 = tol * tol;
        if (rr < (double)tol2 * (double)tol2)
            break; /* converged */

        /* Ap = A*p */
        memset(Ap, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, p, 0.0f, Ap);

        double pAp = 0.0;
        for (int i = 0; i < n; ++i)
            pAp += (double)p[i] * Ap[i];
        if (pAp == 0.0)
            break;

        float alpha = (float)(rr / pAp);
        double rr_new = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            rr_new += (double)r[i] * r[i];
        }
        float beta_cg = (float)(rr_new / (rr == 0.0 ? 1e-300 : rr));
        for (int i = 0; i < n; ++i)
            p[i] = r[i] + beta_cg * p[i];
        rr = rr_new;
    }
    if (iters_out)
        *iters_out = iter;
    if (resid_out)
        *resid_out = (float)sqrt(rr);
    free(r);
    (void)zero;
    (void)one;
    (void)neg_one;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_cg_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                           int *iters_out, double *resid_out) {
    if (!A || !x || !b || n <= 0)
        return FB_STATUS_INVALID_ARG;
    double *r = (double *)malloc(3 * n * sizeof(double));
    if (!r)
        return FB_STATUS_ALLOC_FAILED;
    double *p = r + n;
    double *Ap = r + 2 * n;

    memcpy(r, b, n * sizeof(double));
    memset(Ap, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, Ap);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - Ap[i];
    memcpy(p, r, n * sizeof(double));
    double rr = 0.0;
    for (int i = 0; i < n; ++i)
        rr += r[i] * r[i];

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        if (sqrt(rr) < tol)
            break;
        memset(Ap, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, p, 0.0, Ap);
        double pAp = 0.0;
        for (int i = 0; i < n; ++i)
            pAp += p[i] * Ap[i];
        if (pAp == 0.0)
            break;
        double alpha = rr / pAp;
        double rr_new = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            rr_new += r[i] * r[i];
        }
        double beta_cg = rr_new / rr;
        for (int i = 0; i < n; ++i)
            p[i] = r[i] + beta_cg * p[i];
        rr = rr_new;
    }
    if (iters_out)
        *iters_out = iter;
    if (resid_out)
        *resid_out = sqrt(rr);
    free(r);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * BiCGSTAB — for non-symmetric systems
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_bicgstab_s(fb_sparse_mat_t *A, int n, float *x, const float *b, int max_iter, float tol,
                                 int *iters_out, float *resid_out) {
    if (!A || !x || !b || n <= 0)
        return FB_STATUS_INVALID_ARG;
    float *work = (float *)malloc(6 * n * sizeof(float));
    if (!work)
        return FB_STATUS_ALLOC_FAILED;
    float *r = work;
    float *r0h = work + n;
    float *p = work + 2 * n;
    float *v = work + 3 * n;
    float *s = work + 4 * n;
    float *t = work + 5 * n;

    /* r = b - A*x */
    memset(v, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, v);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - v[i];
    memcpy(r0h, r, n * sizeof(float));
    memcpy(p, r, n * sizeof(float));

    double rho_prev = 1.0, alpha = 1.0, omega = 1.0;
    double rr0 = 0.0;
    for (int i = 0; i < n; ++i)
        rr0 += (double)r[i] * r[i];

    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        if (sqrt(rr0) < (double)tol)
            break;
        double rho = 0.0;
        for (int i = 0; i < n; ++i)
            rho += (double)r0h[i] * r[i];
        double beta = (rho * alpha) / (rho_prev * omega);
        /* p = r + beta*(p - omega*v) */
        for (int i = 0; i < n; ++i)
            p[i] = (float)(r[i] + beta * (p[i] - omega * v[i]));
        /* v = A*p */
        memset(v, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, p, 0.0f, v);
        double r0hv = 0.0;
        for (int i = 0; i < n; ++i)
            r0hv += (double)r0h[i] * v[i];
        alpha = r0hv == 0.0 ? 0.0 : rho / r0hv;
        /* s = r - alpha*v */
        for (int i = 0; i < n; ++i)
            s[i] = (float)(r[i] - alpha * v[i]);
        double ss = 0.0;
        for (int i = 0; i < n; ++i)
            ss += (double)s[i] * s[i];
        if (sqrt(ss) < (double)tol) {
            for (int i = 0; i < n; ++i)
                x[i] += (float)(alpha * p[i]);
            rr0 = ss;
            break;
        }
        /* t = A*s */
        memset(t, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, s, 0.0f, t);
        double ts = 0.0, tt = 0.0;
        for (int i = 0; i < n; ++i) {
            ts += (double)t[i] * s[i];
            tt += (double)t[i] * t[i];
        }
        omega = tt == 0.0 ? 0.0 : ts / tt;
        for (int i = 0; i < n; ++i)
            x[i] += (float)(alpha * p[i] + omega * s[i]);
        for (int i = 0; i < n; ++i)
            r[i] = (float)(s[i] - omega * t[i]);
        rr0 = 0.0;
        for (int i = 0; i < n; ++i)
            rr0 += (double)r[i] * r[i];
        rho_prev = rho;
    }
    if (iters_out)
        *iters_out = iter;
    if (resid_out)
        *resid_out = (float)sqrt(rr0);
    free(work);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_bicgstab_d(fb_sparse_mat_t *A, int n, double *x, const double *b, int max_iter, double tol,
                                 int *iters_out, double *resid_out) {
    /* Identical algorithm with double precision */
    if (!A || !x || !b || n <= 0)
        return FB_STATUS_INVALID_ARG;
    double *work = (double *)malloc(6 * n * sizeof(double));
    if (!work)
        return FB_STATUS_ALLOC_FAILED;
    double *r = work, *r0h = work + n, *p = work + 2 * n, *v = work + 3 * n, *s = work + 4 * n, *t = work + 5 * n;
    memset(v, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, v);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - v[i];
    memcpy(r0h, r, n * sizeof(double));
    memcpy(p, r, n * sizeof(double));
    double rho_p = 1.0, alpha = 1.0, omega = 1.0, rr0 = 0.0;
    for (int i = 0; i < n; ++i)
        rr0 += r[i] * r[i];
    int iter;
    for (iter = 0; iter < max_iter; ++iter) {
        if (sqrt(rr0) < tol)
            break;
        double rho = 0.0;
        for (int i = 0; i < n; ++i)
            rho += r0h[i] * r[i];
        double beta = (rho * alpha) / (rho_p * omega);
        for (int i = 0; i < n; ++i)
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        memset(v, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, p, 0.0, v);
        double r0hv = 0.0;
        for (int i = 0; i < n; ++i)
            r0hv += r0h[i] * v[i];
        alpha = r0hv == 0.0 ? 0.0 : rho / r0hv;
        for (int i = 0; i < n; ++i)
            s[i] = r[i] - alpha * v[i];
        double ss = 0.0;
        for (int i = 0; i < n; ++i)
            ss += s[i] * s[i];
        if (sqrt(ss) < tol) {
            for (int i = 0; i < n; ++i)
                x[i] += alpha * p[i];
            rr0 = ss;
            break;
        }
        memset(t, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, s, 0.0, t);
        double ts = 0.0, tt = 0.0;
        for (int i = 0; i < n; ++i) {
            ts += t[i] * s[i];
            tt += t[i] * t[i];
        }
        omega = tt == 0.0 ? 0.0 : ts / tt;
        for (int i = 0; i < n; ++i)
            x[i] += alpha * p[i] + omega * s[i];
        for (int i = 0; i < n; ++i)
            r[i] = s[i] - omega * t[i];
        rr0 = 0.0;
        for (int i = 0; i < n; ++i)
            rr0 += r[i] * r[i];
        rho_p = rho;
    }
    if (iters_out)
        *iters_out = iter;
    if (resid_out)
        *resid_out = sqrt(rr0);
    free(work);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * GMRES — Arnoldi-based, with restart
 * Simple single-restart (restart==max_iter) reference implementation.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_gmres_s(fb_sparse_mat_t *A, int n, int restart, float *x, const float *b, int max_iter, float tol,
                              int *iters_out, float *resid_out) {
    if (!A || !x || !b || n <= 0)
        return FB_STATUS_INVALID_ARG;
    if (restart <= 0 || restart > max_iter)
        restart = max_iter;
    /* Arnoldi basis V (n x (restart+1)), Hessenberg H (restart+1 x restart)) */
    float *V = (float *)calloc((size_t)(restart + 1) * n, sizeof(float));
    float *H = (float *)calloc((size_t)(restart + 1) * restart, sizeof(float));
    float *cs = (float *)malloc(restart * sizeof(float));
    float *sn = (float *)malloc(restart * sizeof(float));
    float *e1 = (float *)calloc(restart + 1, sizeof(float));
    float *r = (float *)malloc(n * sizeof(float));
    if (!V || !H || !cs || !sn || !e1 || !r) {
        free(V);
        free(H);
        free(cs);
        free(sn);
        free(e1);
        free(r);
        return FB_STATUS_ALLOC_FAILED;
    }

    /* r = b - A*x */
    memset(r, 0, n * sizeof(float));
    fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, x, 0.0f, r);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - r[i];
    float beta = 0.0f;
    for (int i = 0; i < n; ++i)
        beta += r[i] * r[i];
    beta = sqrtf(beta);
    if (beta < tol) {
        if (iters_out)
            *iters_out = 0;
        if (resid_out)
            *resid_out = beta;
        free(V);
        free(H);
        free(cs);
        free(sn);
        free(e1);
        free(r);
        return FB_STATUS_SUCCESS;
    }
    /* v0 = r / beta */
    for (int i = 0; i < n; ++i)
        V[i] = r[i] / beta;
    e1[0] = beta;
    int iter = 0, j;
    for (j = 0; j < restart && iter < max_iter; ++j, ++iter) {
        /* w = A * V_j */
        float *vj = V + j * n;
        float *w = V + (j + 1) * n;
        memset(w, 0, n * sizeof(float));
        fb_sparse_s_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0f, vj, 0.0f, w);
        /* Modified Gram-Schmidt */
        for (int i = 0; i <= j; ++i) {
            float *vi = V + i * n;
            float h = 0.0f;
            for (int k = 0; k < n; ++k)
                h += vi[k] * w[k];
            H[i * restart + j] = h;
            for (int k = 0; k < n; ++k)
                w[k] -= h * vi[k];
        }
        float hn1 = 0.0f;
        for (int k = 0; k < n; ++k)
            hn1 += w[k] * w[k];
        hn1 = sqrtf(hn1);
        H[(j + 1) * restart + j] = hn1;
        if (hn1 > 1e-12f)
            for (int k = 0; k < n; ++k)
                w[k] /= hn1;
        /* Apply previous Givens rotations to new column */
        for (int i = 0; i < j; ++i) {
            float tmp = cs[i] * H[i * restart + j] + sn[i] * H[(i + 1) * restart + j];
            H[(i + 1) * restart + j] = -sn[i] * H[i * restart + j] + cs[i] * H[(i + 1) * restart + j];
            H[i * restart + j] = tmp;
        }
        float hj = H[j * restart + j];
        float hjp = H[(j + 1) * restart + j];
        float denom = sqrtf(hj * hj + hjp * hjp);
        cs[j] = denom > 0.0f ? hj / denom : 1.0f;
        sn[j] = denom > 0.0f ? hjp / denom : 0.0f;
        H[j * restart + j] = cs[j] * hj + sn[j] * hjp;
        H[(j + 1) * restart + j] = 0.0f;
        e1[j + 1] = -sn[j] * e1[j];
        e1[j] = cs[j] * e1[j];
        if (fabsf(e1[j + 1]) < tol) {
            j++;
            break;
        }
    }
    /* Solve upper triangular Hy = e1 */
    float *y = (float *)malloc(j * sizeof(float));
    if (y) {
        for (int i = j - 1; i >= 0; --i) {
            y[i] = e1[i];
            for (int k = i + 1; k < j; ++k)
                y[i] -= H[i * restart + k] * y[k];
            y[i] /= H[i * restart + i];
        }
        for (int k = 0; k < j; ++k) {
            float *vk = V + k * n;
            for (int i = 0; i < n; ++i)
                x[i] += y[k] * vk[i];
        }
        free(y);
    }
    if (iters_out)
        *iters_out = iter;
    if (resid_out)
        *resid_out = fabsf(e1[j < restart ? j : restart - 1]);
    free(V);
    free(H);
    free(cs);
    free(sn);
    free(e1);
    free(r);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_gmres_d(fb_sparse_mat_t *A, int n, int restart, double *x, const double *b, int max_iter,
                              double tol, int *iters_out, double *resid_out) {
    /* Same algorithm, double precision */
    if (!A || !x || !b || n <= 0)
        return FB_STATUS_INVALID_ARG;
    if (restart <= 0 || restart > max_iter)
        restart = max_iter;
    double *V = (double *)calloc((size_t)(restart + 1) * n, sizeof(double));
    double *H = (double *)calloc((size_t)(restart + 1) * restart, sizeof(double));
    double *cs = (double *)malloc(restart * sizeof(double));
    double *sn = (double *)malloc(restart * sizeof(double));
    double *e1 = (double *)calloc(restart + 1, sizeof(double));
    double *r = (double *)malloc(n * sizeof(double));
    if (!V || !H || !cs || !sn || !e1 || !r) {
        free(V);
        free(H);
        free(cs);
        free(sn);
        free(e1);
        free(r);
        return FB_STATUS_ALLOC_FAILED;
    }
    memset(r, 0, n * sizeof(double));
    fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, x, 0.0, r);
    for (int i = 0; i < n; ++i)
        r[i] = b[i] - r[i];
    double beta = 0.0;
    for (int i = 0; i < n; ++i)
        beta += r[i] * r[i];
    beta = sqrt(beta);
    if (beta < tol) {
        if (iters_out)
            *iters_out = 0;
        if (resid_out)
            *resid_out = beta;
        free(V);
        free(H);
        free(cs);
        free(sn);
        free(e1);
        free(r);
        return FB_STATUS_SUCCESS;
    }
    for (int i = 0; i < n; ++i)
        V[i] = r[i] / beta;
    e1[0] = beta;
    int iter = 0, j;
    for (j = 0; j < restart && iter < max_iter; ++j, ++iter) {
        double *vj = V + j * n;
        double *w = V + (j + 1) * n;
        memset(w, 0, n * sizeof(double));
        fb_sparse_d_mv(A, FB_SPARSE_NON_TRANSPOSE, 1.0, vj, 0.0, w);
        for (int i = 0; i <= j; ++i) {
            double *vi = V + i * n;
            double h = 0.0;
            for (int k = 0; k < n; ++k)
                h += vi[k] * w[k];
            H[i * restart + j] = h;
            for (int k = 0; k < n; ++k)
                w[k] -= h * vi[k];
        }
        double hn1 = 0.0;
        for (int k = 0; k < n; ++k)
            hn1 += w[k] * w[k];
        hn1 = sqrt(hn1);
        H[(j + 1) * restart + j] = hn1;
        if (hn1 > 1e-14)
            for (int k = 0; k < n; ++k)
                w[k] /= hn1;
        for (int i = 0; i < j; ++i) {
            double tmp = cs[i] * H[i * restart + j] + sn[i] * H[(i + 1) * restart + j];
            H[(i + 1) * restart + j] = -sn[i] * H[i * restart + j] + cs[i] * H[(i + 1) * restart + j];
            H[i * restart + j] = tmp;
        }
        double hj = H[j * restart + j], hjp = H[(j + 1) * restart + j];
        double denom = sqrt(hj * hj + hjp * hjp);
        cs[j] = denom > 0.0 ? hj / denom : 1.0;
        sn[j] = denom > 0.0 ? hjp / denom : 0.0;
        H[j * restart + j] = cs[j] * hj + sn[j] * hjp;
        H[(j + 1) * restart + j] = 0.0;
        e1[j + 1] = -sn[j] * e1[j];
        e1[j] = cs[j] * e1[j];
        if (fabs(e1[j + 1]) < tol) {
            j++;
            break;
        }
    }
    double *y = (double *)malloc(j * sizeof(double));
    if (y) {
        for (int i = j - 1; i >= 0; --i) {
            y[i] = e1[i];
            for (int k = i + 1; k < j; ++k)
                y[i] -= H[i * restart + k] * y[k];
            y[i] /= H[i * restart + i];
        }
        for (int k = 0; k < j; ++k) {
            double *vk = V + k * n;
            for (int i = 0; i < n; ++i)
                x[i] += y[k] * vk[i];
        }
        free(y);
    }
    if (iters_out)
        *iters_out = iter;
    if (resid_out)
        *resid_out = fabs(j < restart ? e1[j] : e1[restart - 1]);
    free(V);
    free(H);
    free(cs);
    free(sn);
    free(e1);
    free(r);
    return FB_STATUS_SUCCESS;
}

/* sparse_(): Fortran-convention sparse support sentinel.
 * This function has no computational semantics — it is exported solely so that
 * fb_enumerate_and_populate() can detect sparse support by finding the "sparse"
 * stem in the DLL exports and filling ext_ops[FB_OP_SPARSE][FB_CONV_FORTRAN].
 * All real sparse computations are in fb_sparse_s_mv / fb_sparse_d_mv / etc.
 */
FBR_EXPORT void sparse_(void) {
}
