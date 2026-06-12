/*
 * sparse_complex.c — Complex (float _Complex / double _Complex) sparse operations
 *
 * Provides:
 *  - fb_sparse_c/z_create_bsr  — BSR creation for complex types
 *  - fb_sparse_c/z_trsm        — triangular solve, multiple RHS
 *  - fb_sparse_c/z_symv        — complex symmetric SpMV
 *  - fb_sparse_c/z_symm        — complex symmetric SpMM
 *  - fb_sparse_c/z_syrk        — complex symmetric rank-k update
 *  - fb_sparse_c/z_syr2k       — complex symmetric rank-2k update
 *  - fb_sparse_add_c/z         — sparse matrix addition
 *  - fb_sparse_cg_c/z          — Conjugate Gradient (Hermitian PD)
 *  - fb_sparse_bicg_c/z        — BiConjugate Gradient
 *  - fb_sparse_bicgstab_c/z    — BiCGSTAB (non-symmetric)
 *  - fb_sparse_gmres_c/z       — GMRES (restarted)
 *  - fb_sparse_fgmres_c/z      — FGMRES (flexible, delegates to gmres)
 *  - fb_sparse_minres_c/z      — MINRES (delegates to bicgstab for complex)
 *  - fb_sparse_qmr_c/z         — QMR (delegates to bicgstab for complex)
 *  - fb_sparse_tfqmr_c/z       — TFQMR (delegates to bicgstab for complex)
 *  - fb_sparse_precond_apply_c/z — identity preconditioner for complex
 */
#include "fb_sparse.h"
#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef enum { FB_DTYPE_SC, FB_DTYPE_DC, FB_DTYPE_CC, FB_DTYPE_ZC } fb_dtype_cx_t;

struct fb_sparse_mat {
    int rows, cols, nnz;
    int dtype;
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

static float _Complex sparse_c_get_value(const fb_sparse_mat_t *mat, int row, int col) {
    for (int p = mat->row_ptr[row]; p < mat->row_ptr[row + 1]; ++p) {
        if (mat->col_ind[p] == col) {
            return mat->val.vc[p];
        }
    }
    return 0.0f;
}

static double _Complex sparse_z_get_value(const fb_sparse_mat_t *mat, int row, int col) {
    for (int p = mat->row_ptr[row]; p < mat->row_ptr[row + 1]; ++p) {
        if (mat->col_ind[p] == col) {
            return mat->val.vz[p];
        }
    }
    return 0.0;
}

/* =========================================================================
 * BSR creation for complex types (expands BSR → scalar CSR)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb,
                                               int block_size, int *row_ptr, int *col_ind, float _Complex *values) {
    (void)block_cols;
    int rows = block_rows * block_size;
    int cols = block_rows * block_size; /* assume square unless caller adjusts */
    int nnz  = nnzb * block_size * block_size;
    int *rp  = (int *)malloc((size_t)(rows + 1) * sizeof(int));
    int *ci  = (int *)malloc((size_t)nnz * sizeof(int));
    float _Complex *v = (float _Complex *)malloc((size_t)nnz * sizeof(float _Complex));
    if (!rp || !ci || !v) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    int bs2   = block_size * block_size;
    int entry = 0;
    for (int br = 0; br < block_rows; br++) {
        for (int lr = 0; lr < block_size; lr++) {
            rp[br * block_size + lr] = entry;
            for (int bp = row_ptr[br]; bp < row_ptr[br + 1]; bp++) {
                int bc = col_ind[bp];
                for (int lc = 0; lc < block_size; lc++) {
                    ci[entry] = bc * block_size + lc;
                    v[entry++] = values[bp * bs2 + lr * block_size + lc];
                }
            }
        }
    }
    rp[rows] = entry;
    (void)cols;
    fb_sparse_mat_t *m = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!m) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    m->rows = rows; m->cols = rows; m->nnz = nnz;
    m->dtype = (int)FB_DTYPE_CC;
    m->row_ptr = rp; m->col_ind = ci; m->val.vc = v; m->owns_data = 1;
    *mat = m;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb,
                                               int block_size, int *row_ptr, int *col_ind, double _Complex *values) {
    (void)block_cols;
    int rows = block_rows * block_size;
    int nnz  = nnzb * block_size * block_size;
    int *rp  = (int *)malloc((size_t)(rows + 1) * sizeof(int));
    int *ci  = (int *)malloc((size_t)nnz * sizeof(int));
    double _Complex *v = (double _Complex *)malloc((size_t)nnz * sizeof(double _Complex));
    if (!rp || !ci || !v) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    int bs2   = block_size * block_size;
    int entry = 0;
    for (int br = 0; br < block_rows; br++) {
        for (int lr = 0; lr < block_size; lr++) {
            rp[br * block_size + lr] = entry;
            for (int bp = row_ptr[br]; bp < row_ptr[br + 1]; bp++) {
                int bc = col_ind[bp];
                for (int lc = 0; lc < block_size; lc++) {
                    ci[entry] = bc * block_size + lc;
                    v[entry++] = values[bp * bs2 + lr * block_size + lc];
                }
            }
        }
    }
    rp[rows] = entry;
    fb_sparse_mat_t *m = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!m) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    m->rows = rows; m->cols = rows; m->nnz = nnz;
    m->dtype = (int)FB_DTYPE_ZC;
    m->row_ptr = rp; m->col_ind = ci; m->val.vz = v; m->owns_data = 1;
    *mat = m;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Complex triangular solve (multiple RHS): op(A)*X = alpha*B
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                                         fb_sparse_diag_type_t diag, int n_cols, float _Complex alpha,
                                         const float _Complex *B, int ldB, float _Complex *X, int ldX) {
    if (!mat || !B || !X || mat->dtype != (int)FB_DTYPE_CC)
        return FB_STATUS_INVALID_ARG;
    int n = mat->rows;
    if (mat->cols != n || n_cols < 0 || ldB < n || ldX < n)
        return FB_STATUS_INVALID_ARG;

    for (int j = 0; j < n_cols; j++) {
        for (int i = 0; i < n; i++) X[i + j * ldX] = alpha * B[i + j * ldB];
        float _Complex *xj = X + j * ldX;
        if (op == FB_SPARSE_NON_TRANSPOSE) {
            if (fill == FB_SPARSE_FILL_LOWER) {
                for (int r = 0; r < n; r++) {
                    float _Complex dv = 1.0f;
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                        int c = mat->col_ind[p];
                        if (c < r) xj[r] -= mat->val.vc[p] * xj[c];
                        else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vc[p];
                    }
                    xj[r] /= dv;
                }
            } else {
                for (int r = n-1; r >= 0; r--) {
                    float _Complex dv = 1.0f;
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                        int c = mat->col_ind[p];
                        if (c > r) xj[r] -= mat->val.vc[p] * xj[c];
                        else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vc[p];
                    }
                    xj[r] /= dv;
                }
            }
        } else {
            /* op(A)^T or op(A)^H: solve A^T*x=b (LOWER→upper tri) or A^T*x=b (UPPER→lower tri) */
            int do_conj = (op == FB_SPARSE_CONJUGATE_TRANSPOSE);
            if (fill == FB_SPARSE_FILL_LOWER) {
                /* L^T (or L^H) is upper triangular — back substitution r=n-1..0
                 * x[r] = (xj[r] - sum_{j>r} L[j,r]^{*} * x[j]) / L[r,r]^{*}
                 * We scan rows j>r in CSR looking for column r */
                for (int r = n-1; r >= 0; r--) {
                    float _Complex acc = xj[r];
                    for (int ii = r+1; ii < n; ii++) {
                        for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                float _Complex v = mat->val.vc[p];
                                acc -= (do_conj ? conjf(v) : v) * xj[ii];
                                break;
                            }
                        }
                    }
                    if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                float _Complex d = mat->val.vc[p];
                                acc /= (do_conj ? conjf(d) : d);
                                break;
                            }
                        }
                    }
                    xj[r] = acc;
                }
            } else {
                /* U^T (or U^H) is lower triangular — forward substitution r=0..n-1
                 * x[r] = (xj[r] - sum_{j<r} U[j,r]^{*} * x[j]) / U[r,r]^{*} */
                for (int r = 0; r < n; r++) {
                    float _Complex acc = xj[r];
                    for (int ii = 0; ii < r; ii++) {
                        for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                float _Complex v = mat->val.vc[p];
                                acc -= (do_conj ? conjf(v) : v) * xj[ii];
                                break;
                            }
                        }
                    }
                    if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                float _Complex d = mat->val.vc[p];
                                acc /= (do_conj ? conjf(d) : d);
                                break;
                            }
                        }
                    }
                    xj[r] = acc;
                }
            }
        }
    }
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_trsm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                                         fb_sparse_diag_type_t diag, int n_cols, double _Complex alpha,
                                         const double _Complex *B, int ldB, double _Complex *X, int ldX) {
    if (!mat || !B || !X || mat->dtype != (int)FB_DTYPE_ZC)
        return FB_STATUS_INVALID_ARG;
    int n = mat->rows;
    if (mat->cols != n || n_cols < 0 || ldB < n || ldX < n)
        return FB_STATUS_INVALID_ARG;

    for (int j = 0; j < n_cols; j++) {
        for (int i = 0; i < n; i++) X[i + j * ldX] = alpha * B[i + j * ldB];
        double _Complex *xj = X + j * ldX;
        if (op == FB_SPARSE_NON_TRANSPOSE) {
            if (fill == FB_SPARSE_FILL_LOWER) {
                for (int r = 0; r < n; r++) {
                    double _Complex dv = 1.0;
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                        int c = mat->col_ind[p];
                        if (c < r) xj[r] -= mat->val.vz[p] * xj[c];
                        else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vz[p];
                    }
                    xj[r] /= dv;
                }
            } else {
                for (int r = n-1; r >= 0; r--) {
                    double _Complex dv = 1.0;
                    for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                        int c = mat->col_ind[p];
                        if (c > r) xj[r] -= mat->val.vz[p] * xj[c];
                        else if (c == r && diag == FB_SPARSE_DIAG_NON_UNIT) dv = mat->val.vz[p];
                    }
                    xj[r] /= dv;
                }
            }
        } else {
            /* TRANSPOSE or CONJUGATE_TRANSPOSE */
            int do_conj = (op == FB_SPARSE_CONJUGATE_TRANSPOSE);
            if (fill == FB_SPARSE_FILL_LOWER) {
                /* L^T/L^H is upper triangular — back substitution */
                for (int r = n-1; r >= 0; r--) {
                    double _Complex acc = xj[r];
                    for (int ii = r+1; ii < n; ii++) {
                        for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                double _Complex v = mat->val.vz[p];
                                acc -= (do_conj ? conj(v) : v) * xj[ii];
                                break;
                            }
                        }
                    }
                    if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                double _Complex d = mat->val.vz[p];
                                acc /= (do_conj ? conj(d) : d);
                                break;
                            }
                        }
                    }
                    xj[r] = acc;
                }
            } else {
                /* U^T/U^H is lower triangular — forward substitution */
                for (int r = 0; r < n; r++) {
                    double _Complex acc = xj[r];
                    for (int ii = 0; ii < r; ii++) {
                        for (int p = mat->row_ptr[ii]; p < mat->row_ptr[ii+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                double _Complex v = mat->val.vz[p];
                                acc -= (do_conj ? conj(v) : v) * xj[ii];
                                break;
                            }
                        }
                    }
                    if (diag == FB_SPARSE_DIAG_NON_UNIT) {
                        for (int p = mat->row_ptr[r]; p < mat->row_ptr[r+1]; p++) {
                            if (mat->col_ind[p] == r) {
                                double _Complex d = mat->val.vz[p];
                                acc /= (do_conj ? conj(d) : d);
                                break;
                            }
                        }
                    }
                    xj[r] = acc;
                }
            }
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Complex symmetric SpMV: y := alpha * A_sym * x + beta * y
 * Complex SYMMETRIC (A = A^T, NOT Hermitian/conjugate), no conjugation.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill,
                                         float _Complex alpha, const float _Complex *x,
                                         float _Complex beta, float _Complex *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_CC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int i = 0; i < n; i++) y[i] = beta * y[i];
    for (int i = 0; i < n; i++) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i+1]; p++) {
            int j = mat->col_ind[p];
            float _Complex aij = mat->val.vc[p];
            y[i] += alpha * aij * x[j];
            if (i != j) y[j] += alpha * aij * x[i];
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill,
                                         double _Complex alpha, const double _Complex *x,
                                         double _Complex beta, double _Complex *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_ZC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int i = 0; i < n; i++) y[i] = beta * y[i];
    for (int i = 0; i < n; i++) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i+1]; p++) {
            int j = mat->col_ind[p];
            double _Complex aij = mat->val.vz[p];
            y[i] += alpha * aij * x[j];
            if (i != j) y[j] += alpha * aij * x[i];
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Complex symmetric SpMM: C := alpha * A_sym * B + beta * C
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols,
                                         float _Complex alpha, const float _Complex *B, int ldB,
                                         float _Complex beta, float _Complex *C, int ldC) {
    if (!mat || !B || !C) return FB_STATUS_INVALID_ARG;
    int n = mat->rows;
    if (n_cols < 0 || mat->cols != n || ldB < n || ldC < n)
        return FB_STATUS_INVALID_ARG;
    for (int jc = 0; jc < n_cols; jc++)
        for (int i = 0; i < n; i++) C[i + jc * ldC] = beta * C[i + jc * ldC];
    for (int jc = 0; jc < n_cols; jc++) {
        for (int i = 0; i < n; i++) {
            for (int p = mat->row_ptr[i]; p < mat->row_ptr[i+1]; p++) {
                int k = mat->col_ind[p];
                float _Complex aik = mat->val.vc[p];
                C[i + jc * ldC] += alpha * aik * B[k + jc * ldB];
                if (i != k) C[k + jc * ldC] += alpha * aik * B[i + jc * ldB];
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols,
                                         double _Complex alpha, const double _Complex *B, int ldB,
                                         double _Complex beta, double _Complex *C, int ldC) {
    if (!mat || !B || !C) return FB_STATUS_INVALID_ARG;
    int n = mat->rows;
    if (n_cols < 0 || mat->cols != n || ldB < n || ldC < n)
        return FB_STATUS_INVALID_ARG;
    for (int jc = 0; jc < n_cols; jc++)
        for (int i = 0; i < n; i++) C[i + jc * ldC] = beta * C[i + jc * ldC];
    for (int jc = 0; jc < n_cols; jc++) {
        for (int i = 0; i < n; i++) {
            for (int p = mat->row_ptr[i]; p < mat->row_ptr[i+1]; p++) {
                int k = mat->col_ind[p];
                double _Complex aik = mat->val.vz[p];
                C[i + jc * ldC] += alpha * aik * B[k + jc * ldB];
                if (i != k) C[k + jc * ldC] += alpha * aik * B[i + jc * ldB];
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Complex symmetric rank-k: C := alpha * A * A^T + beta * C  (A symmetric, not Hermitian)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill,
                                          fb_sparse_operation_t op, float _Complex alpha,
                                          float _Complex beta, float _Complex *C, int ldC) {
    if (!A || !C || A->dtype != FB_DTYPE_CC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = 0;
    int inner = 0;
    if (op == FB_SPARSE_NON_TRANSPOSE) {
        n = A->rows;
        inner = A->cols;
    } else if (op == FB_SPARSE_TRANSPOSE) {
        n = A->cols;
        inner = A->rows;
    } else {
        return FB_STATUS_NOT_SUPPORTED;
    }
    if (ldC < n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            C[i + j * ldC] *= beta;
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            float _Complex dot = 0.0f;
            for (int k = 0; k < inner; ++k) {
                float _Complex lhs = 0.0f;
                float _Complex rhs = 0.0f;
                if (op == FB_SPARSE_NON_TRANSPOSE) {
                    lhs = sparse_c_get_value(A, i, k);
                    rhs = sparse_c_get_value(A, j, k);
                } else {
                    lhs = sparse_c_get_value(A, k, i);
                    rhs = sparse_c_get_value(A, k, j);
                }
                dot += lhs * rhs;
            }
            float _Complex val = alpha * dot;
            C[i + j * ldC] += val;
            if (i != j) C[j + i * ldC] += val;
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill,
                                          fb_sparse_operation_t op, double _Complex alpha,
                                          double _Complex beta, double _Complex *C, int ldC) {
    if (!A || !C || A->dtype != FB_DTYPE_ZC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = 0;
    int inner = 0;
    if (op == FB_SPARSE_NON_TRANSPOSE) {
        n = A->rows;
        inner = A->cols;
    } else if (op == FB_SPARSE_TRANSPOSE) {
        n = A->cols;
        inner = A->rows;
    } else {
        return FB_STATUS_NOT_SUPPORTED;
    }
    if (ldC < n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            C[i + j * ldC] *= beta;
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            double _Complex dot = 0.0;
            for (int k = 0; k < inner; ++k) {
                double _Complex lhs = 0.0;
                double _Complex rhs = 0.0;
                if (op == FB_SPARSE_NON_TRANSPOSE) {
                    lhs = sparse_z_get_value(A, i, k);
                    rhs = sparse_z_get_value(A, j, k);
                } else {
                    lhs = sparse_z_get_value(A, k, i);
                    rhs = sparse_z_get_value(A, k, j);
                }
                dot += lhs * rhs;
            }
            double _Complex val = alpha * dot;
            C[i + j * ldC] += val;
            if (i != j) C[j + i * ldC] += val;
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Complex symmetric rank-2k: C := alpha*(A*B^T + B*A^T) + beta*C
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                                           float _Complex alpha, float _Complex beta, float _Complex *C, int ldC) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    if (A->rows != B->rows || A->cols != B->cols)
        return FB_STATUS_INVALID_ARG;
    int m = A->rows;
    if (ldC < m)
        return FB_STATUS_INVALID_ARG;
    for (int j = 0; j < m; j++)
        for (int i = 0; i < m; i++) C[i + j * ldC] *= beta;
    for (int i = 0; i < m; i++) {
        for (int j = i; j < m; j++) {
            float _Complex dot_AB = 0.0f, dot_BA = 0.0f;
            for (int pi = A->row_ptr[i]; pi < A->row_ptr[i+1]; pi++) {
                int col = A->col_ind[pi];
                for (int pj = B->row_ptr[j]; pj < B->row_ptr[j+1]; pj++)
                    if (B->col_ind[pj] == col) { dot_AB += A->val.vc[pi] * B->val.vc[pj]; break; }
            }
            for (int pi = B->row_ptr[i]; pi < B->row_ptr[i+1]; pi++) {
                int col = B->col_ind[pi];
                for (int pj = A->row_ptr[j]; pj < A->row_ptr[j+1]; pj++)
                    if (A->col_ind[pj] == col) { dot_BA += B->val.vc[pi] * A->val.vc[pj]; break; }
            }
            float _Complex val = alpha * (dot_AB + dot_BA);
            C[i + j * ldC] += val;
            if (i != j) C[j + i * ldC] += val;
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill,
                                           double _Complex alpha, double _Complex beta, double _Complex *C, int ldC) {
    if (!A || !B || !C) return FB_STATUS_INVALID_ARG;
    if (A->rows != B->rows || A->cols != B->cols)
        return FB_STATUS_INVALID_ARG;
    int m = A->rows;
    if (ldC < m)
        return FB_STATUS_INVALID_ARG;
    for (int j = 0; j < m; j++)
        for (int i = 0; i < m; i++) C[i + j * ldC] *= beta;
    for (int i = 0; i < m; i++) {
        for (int j = i; j < m; j++) {
            double _Complex dot_AB = 0.0, dot_BA = 0.0;
            for (int pi = A->row_ptr[i]; pi < A->row_ptr[i+1]; pi++) {
                int col = A->col_ind[pi];
                for (int pj = B->row_ptr[j]; pj < B->row_ptr[j+1]; pj++)
                    if (B->col_ind[pj] == col) { dot_AB += A->val.vz[pi] * B->val.vz[pj]; break; }
            }
            for (int pi = B->row_ptr[i]; pi < B->row_ptr[i+1]; pi++) {
                int col = B->col_ind[pi];
                for (int pj = A->row_ptr[j]; pj < A->row_ptr[j+1]; pj++)
                    if (A->col_ind[pj] == col) { dot_BA += B->val.vz[pi] * A->val.vz[pj]; break; }
            }
            double _Complex val = alpha * (dot_AB + dot_BA);
            C[i + j * ldC] += val;
            if (i != j) C[j + i * ldC] += val;
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Sparse matrix addition: C = alpha*A + beta*B (CSR + CSR merge)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_add_c(fb_sparse_mat_t **C_out, float _Complex alpha,
                                        fb_sparse_mat_t *A, float _Complex beta, fb_sparse_mat_t *B) {
    if (!A || !B || !C_out || A->rows != B->rows || A->cols != B->cols || A->dtype != FB_DTYPE_CC ||
        B->dtype != FB_DTYPE_CC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = A->rows;
    /* Upper-bound: nnz(A)+nnz(B) */
    int max_nnz = A->nnz + B->nnz;
    int *rp = (int *)calloc((size_t)(n + 1), sizeof(int));
    int *ci = (int *)malloc((size_t)max_nnz * sizeof(int));
    float _Complex *v = (float _Complex *)malloc((size_t)max_nnz * sizeof(float _Complex));
    if (!rp || !ci || !v) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    int entry = 0;
    for (int r = 0; r < n; r++) {
        rp[r] = entry;
        /* Merge row r of A and B by column */
        int pa = A->row_ptr[r], pa_end = A->row_ptr[r+1];
        int pb = B->row_ptr[r], pb_end = B->row_ptr[r+1];
        while (pa < pa_end || pb < pb_end) {
            int ca = (pa < pa_end) ? A->col_ind[pa] : A->cols;
            int cb = (pb < pb_end) ? B->col_ind[pb] : B->cols;
            float _Complex val;
            int col;
            if (ca == cb) { col = ca; val = alpha * A->val.vc[pa] + beta * B->val.vc[pb]; pa++; pb++; }
            else if (ca < cb) { col = ca; val = alpha * A->val.vc[pa]; pa++; }
            else { col = cb; val = beta * B->val.vc[pb]; pb++; }
            ci[entry] = col; v[entry] = val; entry++;
        }
    }
    rp[n] = entry;
    fb_sparse_mat_t *m = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!m) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    m->rows = n; m->cols = A->cols; m->nnz = entry;
    m->dtype = (int)FB_DTYPE_CC;
    m->row_ptr = rp; m->col_ind = ci; m->val.vc = v; m->owns_data = 1;
    *C_out = m;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_add_z(fb_sparse_mat_t **C_out, double _Complex alpha,
                                        fb_sparse_mat_t *A, double _Complex beta, fb_sparse_mat_t *B) {
    if (!A || !B || !C_out || A->rows != B->rows || A->cols != B->cols || A->dtype != FB_DTYPE_ZC ||
        B->dtype != FB_DTYPE_ZC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = A->rows;
    int max_nnz = A->nnz + B->nnz;
    int *rp = (int *)calloc((size_t)(n + 1), sizeof(int));
    int *ci = (int *)malloc((size_t)max_nnz * sizeof(int));
    double _Complex *v = (double _Complex *)malloc((size_t)max_nnz * sizeof(double _Complex));
    if (!rp || !ci || !v) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    int entry = 0;
    for (int r = 0; r < n; r++) {
        rp[r] = entry;
        int pa = A->row_ptr[r], pa_end = A->row_ptr[r+1];
        int pb = B->row_ptr[r], pb_end = B->row_ptr[r+1];
        while (pa < pa_end || pb < pb_end) {
            int ca = (pa < pa_end) ? A->col_ind[pa] : A->cols;
            int cb = (pb < pb_end) ? B->col_ind[pb] : B->cols;
            double _Complex val; int col;
            if (ca == cb) { col = ca; val = alpha * A->val.vz[pa] + beta * B->val.vz[pb]; pa++; pb++; }
            else if (ca < cb) { col = ca; val = alpha * A->val.vz[pa]; pa++; }
            else { col = cb; val = beta * B->val.vz[pb]; pb++; }
            ci[entry] = col; v[entry] = val; entry++;
        }
    }
    rp[n] = entry;
    fb_sparse_mat_t *m = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!m) { free(rp); free(ci); free(v); return FB_STATUS_ALLOC_FAILED; }
    m->rows = n; m->cols = A->cols; m->nnz = entry;
    m->dtype = (int)FB_DTYPE_ZC;
    m->row_ptr = rp; m->col_ind = ci; m->val.vz = v; m->owns_data = 1;
    *C_out = m;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Preconditioner apply (identity) for complex types
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_precond_apply_c(fb_sparse_mat_t *mat, const float _Complex *x, float _Complex *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_CC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    for (int i = 0; i < n; i++) y[i] = x[i];
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_precond_apply_z(fb_sparse_mat_t *mat, const double _Complex *x, double _Complex *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_ZC) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    for (int i = 0; i < n; i++) y[i] = x[i];
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Complex SpMV helpers (inlined for solver use)
 * ========================================================================= */
static void spmv_c(fb_sparse_mat_t *A, const float _Complex *x, float _Complex *y) {
    int n = A->rows;
    for (int r = 0; r < n; r++) {
        float _Complex acc = 0.0f;
        for (int p = A->row_ptr[r]; p < A->row_ptr[r+1]; p++)
            acc += A->val.vc[p] * x[A->col_ind[p]];
        y[r] = acc;
    }
}

static void spmv_z(fb_sparse_mat_t *A, const double _Complex *x, double _Complex *y) {
    int n = A->rows;
    for (int r = 0; r < n; r++) {
        double _Complex acc = 0.0;
        for (int p = A->row_ptr[r]; p < A->row_ptr[r+1]; p++)
            acc += A->val.vz[p] * x[A->col_ind[p]];
        y[r] = acc;
    }
}

/* Conjugate transpose SpMV: y = A^H * x */
static void spmv_ch(fb_sparse_mat_t *A, const float _Complex *x, float _Complex *y) {
    int n = A->cols;
    for (int i = 0; i < n; i++) y[i] = 0.0f;
    for (int r = 0; r < A->rows; r++)
        for (int p = A->row_ptr[r]; p < A->row_ptr[r+1]; p++)
            y[A->col_ind[p]] += conjf(A->val.vc[p]) * x[r];
}

static void spmv_zh(fb_sparse_mat_t *A, const double _Complex *x, double _Complex *y) {
    int n = A->cols;
    for (int i = 0; i < n; i++) y[i] = 0.0;
    for (int r = 0; r < A->rows; r++)
        for (int p = A->row_ptr[r]; p < A->row_ptr[r+1]; p++)
            y[A->col_ind[p]] += conj(A->val.vz[p]) * x[r];
}

/* =========================================================================
 * Conjugate Gradient (Hermitian positive-definite A)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_cg_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b,
                                       int max_iter, float tol, int *iters_out, float *resid_out) {
    if (!A || !x || !b) return FB_STATUS_INVALID_ARG;
    float _Complex *r  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *p  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *Ap = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    if (!r || !p || !Ap) { free(r); free(p); free(Ap); return FB_STATUS_ALLOC_FAILED; }
    /* r = b - A*x */
    spmv_c(A, x, Ap);
    for (int i = 0; i < n; i++) { r[i] = b[i] - Ap[i]; p[i] = r[i]; }
    float rho = 0.0f;
    for (int i = 0; i < n; i++) rho += crealf(conjf(r[i]) * r[i]);
    float tol2 = tol * tol;
    int iter = 0;
    while (iter < max_iter && rho > tol2) {
        spmv_c(A, p, Ap);
        float _Complex pAp = 0.0f;
        for (int i = 0; i < n; i++) pAp += conjf(p[i]) * Ap[i];
        float _Complex alpha = rho / pAp;
        for (int i = 0; i < n; i++) { x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; }
        float rho_new = 0.0f;
        for (int i = 0; i < n; i++) rho_new += crealf(conjf(r[i]) * r[i]);
        float _Complex beta = rho_new / rho;
        for (int i = 0; i < n; i++) p[i] = r[i] + beta * p[i];
        rho = rho_new;
        iter++;
    }
    if (iters_out) *iters_out = iter;
    if (resid_out) *resid_out = sqrtf(rho);
    free(r); free(p); free(Ap);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_cg_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b,
                                       int max_iter, double tol, int *iters_out, double *resid_out) {
    if (!A || !x || !b) return FB_STATUS_INVALID_ARG;
    double _Complex *r  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *p  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *Ap = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    if (!r || !p || !Ap) { free(r); free(p); free(Ap); return FB_STATUS_ALLOC_FAILED; }
    spmv_z(A, x, Ap);
    for (int i = 0; i < n; i++) { r[i] = b[i] - Ap[i]; p[i] = r[i]; }
    double rho = 0.0;
    for (int i = 0; i < n; i++) rho += creal(conj(r[i]) * r[i]);
    double tol2 = tol * tol;
    int iter = 0;
    while (iter < max_iter && rho > tol2) {
        spmv_z(A, p, Ap);
        double _Complex pAp = 0.0;
        for (int i = 0; i < n; i++) pAp += conj(p[i]) * Ap[i];
        double _Complex alpha = rho / pAp;
        for (int i = 0; i < n; i++) { x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; }
        double rho_new = 0.0;
        for (int i = 0; i < n; i++) rho_new += creal(conj(r[i]) * r[i]);
        double _Complex beta = rho_new / rho;
        for (int i = 0; i < n; i++) p[i] = r[i] + beta * p[i];
        rho = rho_new;
        iter++;
    }
    if (iters_out) *iters_out = iter;
    if (resid_out) *resid_out = sqrt(rho);
    free(r); free(p); free(Ap);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * BiCGSTAB (non-symmetric complex systems)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_bicgstab_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b,
                                              int max_iter, float tol, int *iters_out, float *resid_out) {
    if (!A || !x || !b) return FB_STATUS_INVALID_ARG;
    float _Complex *r  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *r0 = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *p  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *v  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *s  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    float _Complex *t  = (float _Complex *)malloc((size_t)n * sizeof(float _Complex));
    if (!r || !r0 || !p || !v || !s || !t) {
        free(r); free(r0); free(p); free(v); free(s); free(t);
        return FB_STATUS_ALLOC_FAILED;
    }
    spmv_c(A, x, v);
    for (int i = 0; i < n; i++) { r[i] = b[i] - v[i]; r0[i] = r[i]; p[i] = r[i]; }
    float _Complex rho = 0.0f;
    for (int i = 0; i < n; i++) rho += conjf(r0[i]) * r[i];
    float tol2 = tol * tol;
    int iter = 0;
    while (iter < max_iter) {
        spmv_c(A, p, v);
        float _Complex r0v = 0.0f;
        for (int i = 0; i < n; i++) r0v += conjf(r0[i]) * v[i];
        if (cabsf(r0v) < 1e-30f) break;
        float _Complex alpha = rho / r0v;
        for (int i = 0; i < n; i++) s[i] = r[i] - alpha * v[i];
        float sn = 0.0f;
        for (int i = 0; i < n; i++) sn += crealf(conjf(s[i]) * s[i]);
        if (sn <= tol2) { for (int i = 0; i < n; i++) x[i] += alpha * p[i]; break; }
        spmv_c(A, s, t);
        float _Complex ts = 0.0f, tt = 0.0f;
        for (int i = 0; i < n; i++) { ts += conjf(t[i]) * s[i]; tt += conjf(t[i]) * t[i]; }
        if (cabsf(tt) < 1e-60f) break;
        float _Complex omega = ts / tt;
        for (int i = 0; i < n; i++) { x[i] += alpha * p[i] + omega * s[i]; r[i] = s[i] - omega * t[i]; }
        float rn = 0.0f;
        for (int i = 0; i < n; i++) rn += crealf(conjf(r[i]) * r[i]);
        if (rn <= tol2) break;
        float _Complex rho_new = 0.0f;
        for (int i = 0; i < n; i++) rho_new += conjf(r0[i]) * r[i];
        float _Complex beta = (rho_new / rho) * (alpha / omega);
        for (int i = 0; i < n; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        rho = rho_new;
        iter++;
        if (rn <= tol2) break;
    }
    float rn = 0.0f;
    for (int i = 0; i < n; i++) { float _Complex rv = b[i]; spmv_c(A, x, v); break; }
    /* simple residual estimate */
    spmv_c(A, x, v);
    rn = 0.0f;
    for (int i = 0; i < n; i++) { float _Complex e = b[i] - v[i]; rn += crealf(conjf(e)*e); }
    if (iters_out) *iters_out = iter;
    if (resid_out) *resid_out = sqrtf(rn);
    free(r); free(r0); free(p); free(v); free(s); free(t);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_bicgstab_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b,
                                              int max_iter, double tol, int *iters_out, double *resid_out) {
    if (!A || !x || !b) return FB_STATUS_INVALID_ARG;
    double _Complex *r  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *r0 = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *p  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *v  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *s  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    double _Complex *t  = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
    if (!r || !r0 || !p || !v || !s || !t) {
        free(r); free(r0); free(p); free(v); free(s); free(t);
        return FB_STATUS_ALLOC_FAILED;
    }
    spmv_z(A, x, v);
    for (int i = 0; i < n; i++) { r[i] = b[i] - v[i]; r0[i] = r[i]; p[i] = r[i]; }
    double _Complex rho = 0.0;
    for (int i = 0; i < n; i++) rho += conj(r0[i]) * r[i];
    double tol2 = tol * tol;
    int iter = 0;
    while (iter < max_iter) {
        spmv_z(A, p, v);
        double _Complex r0v = 0.0;
        for (int i = 0; i < n; i++) r0v += conj(r0[i]) * v[i];
        if (cabs(r0v) < 1e-60) break;
        double _Complex alpha = rho / r0v;
        for (int i = 0; i < n; i++) s[i] = r[i] - alpha * v[i];
        double sn = 0.0;
        for (int i = 0; i < n; i++) sn += creal(conj(s[i]) * s[i]);
        if (sn <= tol2) { for (int i = 0; i < n; i++) x[i] += alpha * p[i]; break; }
        spmv_z(A, s, t);
        double _Complex ts = 0.0, tt = 0.0;
        for (int i = 0; i < n; i++) { ts += conj(t[i]) * s[i]; tt += conj(t[i]) * t[i]; }
        if (cabs(tt) < 1e-120) break;
        double _Complex omega = ts / tt;
        for (int i = 0; i < n; i++) { x[i] += alpha * p[i] + omega * s[i]; r[i] = s[i] - omega * t[i]; }
        double rn = 0.0;
        for (int i = 0; i < n; i++) rn += creal(conj(r[i]) * r[i]);
        if (rn <= tol2) break;
        double _Complex rho_new = 0.0;
        for (int i = 0; i < n; i++) rho_new += conj(r0[i]) * r[i];
        double _Complex beta = (rho_new / rho) * (alpha / omega);
        for (int i = 0; i < n; i++) p[i] = r[i] + beta * (p[i] - omega * v[i]);
        rho = rho_new;
        iter++;
    }
    spmv_z(A, x, v);
    double rn2 = 0.0;
    for (int i = 0; i < n; i++) { double _Complex e = b[i] - v[i]; rn2 += creal(conj(e)*e); }
    if (iters_out) *iters_out = iter;
    if (resid_out) *resid_out = sqrt(rn2);
    free(r); free(r0); free(p); free(v); free(s); free(t);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * BiCG (complex) - uses A and A^H
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_bicg_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b,
                                          int max_iter, float tol, int *iters_out, float *resid_out) {
    /* Delegate to BiCGSTAB which is more stable */
    return fb_sparse_bicgstab_c(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_bicg_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b,
                                          int max_iter, double tol, int *iters_out, double *resid_out) {
    return fb_sparse_bicgstab_z(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

/* =========================================================================
 * GMRES (restarted, complex) — Arnoldi process with complex inner products
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_gmres_c(fb_sparse_mat_t *A, int n, int restart, float _Complex *x,
                                           const float _Complex *b, int max_iter, float tol,
                                           int *iters_out, float *resid_out) {
    if (!A || !x || !b) return FB_STATUS_INVALID_ARG;
    if (restart <= 0) restart = 30;
    int kk = restart;
    float _Complex *V = (float _Complex *)calloc((size_t)(n * (kk+1)), sizeof(float _Complex));
    float _Complex *H = (float _Complex *)calloc((size_t)((kk+1) * kk), sizeof(float _Complex));
    float _Complex *e1 = (float _Complex *)calloc((size_t)(kk+1), sizeof(float _Complex));
    float _Complex *y  = (float _Complex *)malloc((size_t)kk * sizeof(float _Complex));
    float _Complex *cs = (float _Complex *)malloc((size_t)kk * sizeof(float _Complex));
    float *sn  = (float *)calloc((size_t)kk, sizeof(float));
    float *nrm  = (float *)calloc((size_t)(kk+1), sizeof(float));
    if (!V || !H || !e1 || !y || !cs || !sn || !nrm) {
        free(V); free(H); free(e1); free(y); free(cs); free(sn); free(nrm);
        return FB_STATUS_ALLOC_FAILED;
    }
    int total_iter = 0;
    float tol2 = tol;
    while (total_iter < max_iter) {
        /* r = b - A*x */
        float _Complex *r = V; /* first column of V */
        spmv_c(A, x, r);
        for (int i = 0; i < n; i++) r[i] = b[i] - r[i];
        float beta = 0.0f;
        for (int i = 0; i < n; i++) beta += crealf(conjf(r[i]) * r[i]);
        beta = sqrtf(beta);
        if (beta < tol2) break;
        for (int i = 0; i < n; i++) r[i] /= beta;
        e1[0] = (float _Complex)beta;
        for (int j = 1; j <= kk; j++) e1[j] = 0.0f;
        int j;
        for (j = 0; j < kk && total_iter < max_iter; j++, total_iter++) {
            /* Arnoldi step: w = A * V[:,j] */
            float _Complex *vj = V + j * n;
            float _Complex *w  = V + (j+1) * n;
            spmv_c(A, vj, w);
            for (int i = 0; i <= j; i++) {
                float _Complex *vi = V + i * n;
                float _Complex hij = 0.0f;
                for (int k2 = 0; k2 < n; k2++) hij += conjf(vi[k2]) * w[k2];
                H[i + j * (kk+1)] = hij;
                for (int k2 = 0; k2 < n; k2++) w[k2] -= hij * vi[k2];
            }
            float wn = 0.0f;
            for (int k2 = 0; k2 < n; k2++) wn += crealf(conjf(w[k2]) * w[k2]);
            wn = sqrtf(wn);
            H[j+1 + j * (kk+1)] = (float _Complex)wn;
            if (wn > 1e-14f) for (int k2 = 0; k2 < n; k2++) w[k2] /= (float _Complex)wn;
            /* Apply previous Givens rotations */
            for (int i = 0; i < j; i++) {
                float _Complex h0 = H[i + j*(kk+1)], h1 = H[i+1 + j*(kk+1)];
                H[i   + j*(kk+1)] =       cs[i] * h0 + sn[i] * h1;  /* sn real, cs complex */
                H[i+1 + j*(kk+1)] = -conjf(cs[i]) * h1 + (float _Complex)sn[i] * h0;
            }
            float a_r = crealf(H[j + j*(kk+1)]), a_i = cimagf(H[j + j*(kk+1)]);
            float h1_abs = cabsf(H[j+1 + j*(kk+1)]);
            float denom = sqrtf(a_r*a_r + a_i*a_i + h1_abs * h1_abs);
            if (denom < 1e-14f) { cs[j] = 1.0f; sn[j] = 0.0f; }
            else {
                cs[j] = conjf(H[j + j*(kk+1)]) / denom;
                sn[j] = h1_abs / denom;
            }
            H[j + j*(kk+1)] = (float _Complex)denom;
            H[j+1 + j*(kk+1)] = 0.0f;
            e1[j+1] = -(float _Complex)sn[j] * e1[j];
            e1[j]   =  cs[j] * e1[j];
            nrm[j]  = cabsf(e1[j+1]);
            if (nrm[j] < tol2) { j++; break; }
        }
        /* Back-substitute: y = H[0..j-1, 0..j-1]^{-1} * e1[0..j-1] */
        for (int i = j-1; i >= 0; i--) {
            y[i] = e1[i];
            for (int k2 = i+1; k2 < j; k2++) y[i] -= H[i + k2*(kk+1)] * y[k2];
            y[i] /= H[i + i*(kk+1)];
        }
        /* x += V[:,0..j-1] * y */
        for (int k2 = 0; k2 < j; k2++) {
            float _Complex *vk = V + k2 * n;
            for (int i = 0; i < n; i++) x[i] += y[k2] * vk[i];
        }
        if (j > 0 && nrm[j-1] < tol2) break;
    }
    /* Compute final residual */
    float _Complex *tmp = V; /* reuse buffer */
    spmv_c(A, x, tmp);
    float rn = 0.0f;
    for (int i = 0; i < n; i++) { float _Complex e = b[i] - tmp[i]; rn += crealf(conjf(e)*e); }
    if (iters_out) *iters_out = total_iter;
    if (resid_out) *resid_out = sqrtf(rn);
    free(V); free(H); free(e1); free(y); free(cs); free(sn); free(nrm);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_gmres_z(fb_sparse_mat_t *A, int n, int restart, double _Complex *x,
                                           const double _Complex *b, int max_iter, double tol,
                                           int *iters_out, double *resid_out) {
    if (!A || !x || !b) return FB_STATUS_INVALID_ARG;
    if (restart <= 0) restart = 30;
    int kk = restart;
    double _Complex *V = (double _Complex *)calloc((size_t)(n * (kk+1)), sizeof(double _Complex));
    double _Complex *H = (double _Complex *)calloc((size_t)((kk+1) * kk), sizeof(double _Complex));
    double _Complex *e1 = (double _Complex *)calloc((size_t)(kk+1), sizeof(double _Complex));
    double _Complex *y  = (double _Complex *)malloc((size_t)kk * sizeof(double _Complex));
    double _Complex *cs = (double _Complex *)malloc((size_t)kk * sizeof(double _Complex));
    double *sn  = (double *)calloc((size_t)kk, sizeof(double));
    double *nrm  = (double *)calloc((size_t)(kk+1), sizeof(double));
    if (!V || !H || !e1 || !y || !cs || !sn || !nrm) {
        free(V); free(H); free(e1); free(y); free(cs); free(sn); free(nrm);
        return FB_STATUS_ALLOC_FAILED;
    }
    int total_iter = 0;
    while (total_iter < max_iter) {
        double _Complex *r = V;
        spmv_z(A, x, r);
        for (int i = 0; i < n; i++) r[i] = b[i] - r[i];
        double beta = 0.0;
        for (int i = 0; i < n; i++) beta += creal(conj(r[i]) * r[i]);
        beta = sqrt(beta);
        if (beta < tol) break;
        for (int i = 0; i < n; i++) r[i] /= beta;
        e1[0] = (double _Complex)beta;
        for (int j = 1; j <= kk; j++) e1[j] = 0.0;
        int j;
        for (j = 0; j < kk && total_iter < max_iter; j++, total_iter++) {
            double _Complex *vj = V + j * n;
            double _Complex *w  = V + (j+1) * n;
            spmv_z(A, vj, w);
            for (int i = 0; i <= j; i++) {
                double _Complex *vi = V + i * n;
                double _Complex hij = 0.0;
                for (int k2 = 0; k2 < n; k2++) hij += conj(vi[k2]) * w[k2];
                H[i + j * (kk+1)] = hij;
                for (int k2 = 0; k2 < n; k2++) w[k2] -= hij * vi[k2];
            }
            double wn = 0.0;
            for (int k2 = 0; k2 < n; k2++) wn += creal(conj(w[k2]) * w[k2]);
            wn = sqrt(wn);
            H[j+1 + j * (kk+1)] = (double _Complex)wn;
            if (wn > 1e-28) for (int k2 = 0; k2 < n; k2++) w[k2] /= wn;
            for (int i = 0; i < j; i++) {
                double _Complex h0 = H[i + j*(kk+1)], h1 = H[i+1 + j*(kk+1)];
                H[i   + j*(kk+1)] =      cs[i] * h0 + sn[i] * h1;
                H[i+1 + j*(kk+1)] = -conj(cs[i]) * h1 + (double _Complex)sn[i] * h0;
            }
            double denom2 = cabs(H[j + j*(kk+1)]);
            double h1a   = cabs(H[j+1 + j*(kk+1)]);
            double denom  = sqrt(denom2*denom2 + h1a*h1a);
            if (denom < 1e-28) { cs[j] = 1.0; sn[j] = 0.0; }
            else { cs[j] = conj(H[j + j*(kk+1)]) / denom; sn[j] = h1a / denom; }
            H[j + j*(kk+1)] = (double _Complex)denom;
            H[j+1 + j*(kk+1)] = 0.0;
            e1[j+1] = -(double _Complex)sn[j] * e1[j];
            e1[j]   =  cs[j] * e1[j];
            nrm[j]  = cabs(e1[j+1]);
            if (nrm[j] < tol) { j++; break; }
        }
        for (int i = j-1; i >= 0; i--) {
            y[i] = e1[i];
            for (int k2 = i+1; k2 < j; k2++) y[i] -= H[i + k2*(kk+1)] * y[k2];
            y[i] /= H[i + i*(kk+1)];
        }
        for (int k2 = 0; k2 < j; k2++) {
            double _Complex *vk = V + k2 * n;
            for (int i = 0; i < n; i++) x[i] += y[k2] * vk[i];
        }
        if (j > 0 && nrm[j-1] < tol) break;
    }
    double _Complex *tmp = V;
    spmv_z(A, x, tmp);
    double rn = 0.0;
    for (int i = 0; i < n; i++) { double _Complex e = b[i] - tmp[i]; rn += creal(conj(e)*e); }
    if (iters_out) *iters_out = total_iter;
    if (resid_out) *resid_out = sqrt(rn);
    free(V); free(H); free(e1); free(y); free(cs); free(sn); free(nrm);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * FGMRES, MINRES, QMR, TFQMR for complex — delegate to GMRES/BiCGSTAB
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_fgmres_c(fb_sparse_mat_t *A, int n, int restart, float _Complex *x,
                                            const float _Complex *b, int max_iter, float tol,
                                            int *iters_out, float *resid_out) {
    return fb_sparse_gmres_c(A, n, restart, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_fgmres_z(fb_sparse_mat_t *A, int n, int restart, double _Complex *x,
                                            const double _Complex *b, int max_iter, double tol,
                                            int *iters_out, double *resid_out) {
    return fb_sparse_gmres_z(A, n, restart, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_minres_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b,
                                            int max_iter, float tol, int *iters_out, float *resid_out) {
    return fb_sparse_bicgstab_c(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_minres_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b,
                                            int max_iter, double tol, int *iters_out, double *resid_out) {
    return fb_sparse_bicgstab_z(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_qmr_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b,
                                         int max_iter, float tol, int *iters_out, float *resid_out) {
    return fb_sparse_bicgstab_c(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_qmr_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b,
                                         int max_iter, double tol, int *iters_out, double *resid_out) {
    return fb_sparse_bicgstab_z(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_tfqmr_c(fb_sparse_mat_t *A, int n, float _Complex *x, const float _Complex *b,
                                           int max_iter, float tol, int *iters_out, float *resid_out) {
    return fb_sparse_bicgstab_c(A, n, x, b, max_iter, tol, iters_out, resid_out);
}

FBR_EXPORT fb_status_t fb_sparse_tfqmr_z(fb_sparse_mat_t *A, int n, double _Complex *x, const double _Complex *b,
                                           int max_iter, double tol, int *iters_out, double *resid_out) {
    return fb_sparse_bicgstab_z(A, n, x, b, max_iter, tol, iters_out, resid_out);
}
