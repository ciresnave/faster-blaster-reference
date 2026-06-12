/*
 * sparse_extras.c — Remaining sparse utility functions
 *
 * Provides implementations for:
 *  - Metadata setters (set_diag_type, set_fill_mode, set_matrix_type)
 *  - Matrix copy and format conversion
 *  - CSC format creator
 *  - Generic precision-dispatch wrappers (fb_sparse_spmv, fb_sparse_spmm)
 *  - Symmetric SpMV/SpMM (fb_sparse_{s,d}_symv/symm)
 *  - Symmetric rank-k/2k updates (fb_sparse_{s,d}_syrk/syr2k)
 *  - Structured 2:4 sparsity helpers
 *  - Solver object API (delegates to iterative solvers)
 */
#include "fb_sparse.h"
#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>

/* Internal struct (same layout as sparse_mat.c) */
typedef enum { FB_DTYPE_S_E, FB_DTYPE_D_E, FB_DTYPE_C_E, FB_DTYPE_Z_E } fb_dtype_e_t;
struct fb_sparse_mat {
    int rows, cols, nnz;
    int dtype; /* fb_dtype_e_t */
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

static float sparse_s_get_value(const fb_sparse_mat_t *mat, int row, int col) {
    for (int p = mat->row_ptr[row]; p < mat->row_ptr[row + 1]; ++p) {
        if (mat->col_ind[p] == col) {
            return mat->val.vs[p];
        }
    }
    return 0.0f;
}

static double sparse_d_get_value(const fb_sparse_mat_t *mat, int row, int col) {
    for (int p = mat->row_ptr[row]; p < mat->row_ptr[row + 1]; ++p) {
        if (mat->col_ind[p] == col) {
            return mat->val.vd[p];
        }
    }
    return 0.0;
}

/* =========================================================================
 * Metadata setters (no-op in reference implementation)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_set_diag_type(fb_sparse_mat_t *mat, fb_sparse_diag_type_t diag_type) {
    if (!mat) {
        return FB_STATUS_INVALID_ARG;
    }
    (void)diag_type; /* hint only — reference impl ignores */
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_set_fill_mode(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill_mode) {
    if (!mat) {
        return FB_STATUS_INVALID_ARG;
    }
    (void)fill_mode;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_set_matrix_type(fb_sparse_mat_t *mat, fb_sparse_matrix_type_t matrix_type) {
    if (!mat) {
        return FB_STATUS_INVALID_ARG;
    }
    (void)matrix_type;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Matrix copy
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_copy(fb_sparse_mat_t **dst, fb_sparse_mat_t *src) {
    if (!dst || !src) {
        return FB_STATUS_INVALID_ARG;
    }
    fb_sparse_mat_t *out = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!out) {
        return FB_STATUS_ALLOC_FAILED;
    }
    out->rows = src->rows;
    out->cols = src->cols;
    out->nnz = src->nnz;
    out->dtype = src->dtype;
    out->owns_data = 1;

    out->row_ptr = (int *)malloc((src->rows + 1) * sizeof(int));
    out->col_ind = (int *)malloc(src->nnz * sizeof(int));
    if (!out->row_ptr || !out->col_ind) {
        free(out->row_ptr);
        free(out->col_ind);
        free(out);
        return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(out->row_ptr, src->row_ptr, (src->rows + 1) * sizeof(int));
    memcpy(out->col_ind, src->col_ind, src->nnz * sizeof(int));

    size_t val_sz = 0;
    void *val_dst = NULL;
    void *val_src = NULL;

    switch (src->dtype) {
    case FB_DTYPE_S_E:
        val_sz = src->nnz * sizeof(float);
        out->val.vs = (float *)malloc(val_sz);
        val_dst = out->val.vs;
        val_src = src->val.vs;
        break;
    case FB_DTYPE_D_E:
        val_sz = src->nnz * sizeof(double);
        out->val.vd = (double *)malloc(val_sz);
        val_dst = out->val.vd;
        val_src = src->val.vd;
        break;
    case FB_DTYPE_C_E:
        val_sz = src->nnz * sizeof(float _Complex);
        out->val.vc = (float _Complex *)malloc(val_sz);
        val_dst = out->val.vc;
        val_src = src->val.vc;
        break;
    case FB_DTYPE_Z_E:
    default:
        val_sz = src->nnz * sizeof(double _Complex);
        out->val.vz = (double _Complex *)malloc(val_sz);
        val_dst = out->val.vz;
        val_src = src->val.vz;
        break;
    }
    if (!val_dst) {
        free(out->row_ptr);
        free(out->col_ind);
        free(out);
        return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(val_dst, val_src, val_sz);
    *dst = out;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Format conversion
 * The reference implementation stores everything as CSR internally.
 * fb_sparse_convert_csr / convert_coo / convert_bsr all return a CSR copy
 * (format tag is just metadata).
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_convert_csr(fb_sparse_mat_t **dst, fb_sparse_mat_t *src) {
    return fb_sparse_copy(dst, src);
}

FBR_EXPORT fb_status_t fb_sparse_convert_coo(fb_sparse_mat_t **dst, fb_sparse_mat_t *src) {
    /* Reference: store as CSR (COO tag is metadata only) */
    return fb_sparse_copy(dst, src);
}

FBR_EXPORT fb_status_t fb_sparse_convert_bsr(fb_sparse_mat_t **dst, fb_sparse_mat_t *src, int block_size) {
    (void)block_size;
    return fb_sparse_copy(dst, src);
}

/* =========================================================================
 * CSC format creator (transposes CSR indices)
 * ========================================================================= */
static fb_status_t csc_to_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind_in,
                              void *values, int dtype) {
    /* Convert CSC → CSR by counting column frequencies then sorting */
    int *row_ptr = (int *)calloc(rows + 1, sizeof(int));
    int *col_ind = (int *)malloc(nnz * sizeof(int));
    if (!row_ptr || !col_ind) {
        free(row_ptr);
        free(col_ind);
        return FB_STATUS_ALLOC_FAILED;
    }
    /* Count elements per row */
    for (int j = 0; j < nnz; ++j) {
        row_ptr[row_ind_in[j] + 1]++;
    }
    /* Prefix sum */
    for (int i = 1; i <= rows; ++i) {
        row_ptr[i] += row_ptr[i - 1];
    }
    /* Fill col_ind and values in CSR order */
    int val_sz_elem = (dtype == (int)FB_DTYPE_S_E)   ? (int)sizeof(float)
                      : (dtype == (int)FB_DTYPE_D_E) ? (int)sizeof(double)
                      : (dtype == (int)FB_DTYPE_C_E) ? (int)sizeof(float _Complex)
                                                     : (int)sizeof(double _Complex);
    char *val_csr = (char *)malloc(nnz * val_sz_elem);
    if (!val_csr) {
        free(row_ptr);
        free(col_ind);
        return FB_STATUS_ALLOC_FAILED;
    }
    int *pos = (int *)calloc(rows, sizeof(int));
    if (!pos) {
        free(row_ptr);
        free(col_ind);
        free(val_csr);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int j = 0; j < cols; ++j) {
        for (int p = col_ptr[j]; p < col_ptr[j + 1]; ++p) {
            int r = row_ind_in[p];
            int dest = row_ptr[r] + pos[r]++;
            col_ind[dest] = j;
            memcpy(val_csr + dest * val_sz_elem, (char *)values + p * val_sz_elem, val_sz_elem);
        }
    }
    free(pos);

    fb_sparse_mat_t *out = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!out) {
        free(row_ptr);
        free(col_ind);
        free(val_csr);
        return FB_STATUS_ALLOC_FAILED;
    }
    out->rows = rows;
    out->cols = cols;
    out->nnz = nnz;
    out->dtype = dtype;
    out->owns_data = 1;
    out->row_ptr = row_ptr;
    out->col_ind = col_ind;
    switch (dtype) {
    case (int)FB_DTYPE_S_E:
        out->val.vs = (float *)val_csr;
        break;
    case (int)FB_DTYPE_D_E:
        out->val.vd = (double *)val_csr;
        break;
    case (int)FB_DTYPE_C_E:
        out->val.vc = (float _Complex *)val_csr;
        break;
    default:
        out->val.vz = (double _Complex *)val_csr;
        break;
    }
    *mat = out;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_s_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   float *values) {
    return csc_to_csr(mat, rows, cols, nnz, col_ptr, row_ind, values, (int)FB_DTYPE_S_E);
}

FBR_EXPORT fb_status_t fb_sparse_d_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   double *values) {
    return csc_to_csr(mat, rows, cols, nnz, col_ptr, row_ind, values, (int)FB_DTYPE_D_E);
}

FBR_EXPORT fb_status_t fb_sparse_c_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   float _Complex *values) {
    return csc_to_csr(mat, rows, cols, nnz, col_ptr, row_ind, values, (int)FB_DTYPE_C_E);
}

FBR_EXPORT fb_status_t fb_sparse_z_create_csc(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *col_ptr, int *row_ind,
                                   double _Complex *values) {
    return csc_to_csr(mat, rows, cols, nnz, col_ptr, row_ind, values, (int)FB_DTYPE_Z_E);
}

/* =========================================================================
 * Generic precision-dispatch: fb_sparse_spmv / fb_sparse_spmm
 * Dispatches to precison-specific variant based on matrix dtype field.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_spmv(fb_sparse_mat_t *mat, fb_sparse_operation_t op, const void *alpha, const void *x,
                           const void *beta, void *y) {
    if (!mat || !alpha || !x || !beta || !y) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (mat->dtype) {
    case (int)FB_DTYPE_S_E:
        return fb_sparse_s_mv(mat, op, *(const float *)alpha, (const float *)x, *(const float *)beta, (float *)y);
    case (int)FB_DTYPE_D_E:
        return fb_sparse_d_mv(mat, op, *(const double *)alpha, (const double *)x, *(const double *)beta, (double *)y);
    case (int)FB_DTYPE_C_E:
        return fb_sparse_c_mv(mat, op, *(const float _Complex *)alpha, (const float _Complex *)x,
                              *(const float _Complex *)beta, (float _Complex *)y);
    case (int)FB_DTYPE_Z_E:
    default:
        return fb_sparse_z_mv(mat, op, *(const double _Complex *)alpha, (const double _Complex *)x,
                              *(const double _Complex *)beta, (double _Complex *)y);
    }
}

FBR_EXPORT fb_status_t fb_sparse_spmm(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, const void *alpha, const void *B,
                           int ldB, const void *beta, void *C, int ldC) {
    if (!mat || !alpha || !B || !beta || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    switch (mat->dtype) {
    case (int)FB_DTYPE_S_E:
        return fb_sparse_s_mm(mat, op, n_cols, *(const float *)alpha, (const float *)B, ldB, *(const float *)beta,
                              (float *)C, ldC);
    case (int)FB_DTYPE_D_E:
        return fb_sparse_d_mm(mat, op, n_cols, *(const double *)alpha, (const double *)B, ldB, *(const double *)beta,
                              (double *)C, ldC);
    case (int)FB_DTYPE_C_E:
        return fb_sparse_c_mm(mat, op, n_cols, *(const float _Complex *)alpha, (const float _Complex *)B, ldB,
                              *(const float _Complex *)beta, (float _Complex *)C, ldC);
    case (int)FB_DTYPE_Z_E:
    default:
        return fb_sparse_z_mm(mat, op, n_cols, *(const double _Complex *)alpha, (const double _Complex *)B, ldB,
                              *(const double _Complex *)beta, (double _Complex *)C, ldC);
    }
}

/* =========================================================================
 * Symmetric SpMV: y := alpha * A_sym * x + beta * y
 * Same as Hermitian SpMV but conjugation is replaced by simple symmetry.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float alpha, const float *x, float beta,
                             float *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_S_E) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    float *vs = mat->val.vs;
    for (int i = 0; i < n; i++) {
        y[i] = beta * y[i];
    }
    for (int i = 0; i < n; i++) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
            int j = mat->col_ind[p];
            float aij = vs[p];
            y[i] += alpha * aij * x[j];
            if (i != j) {
                y[j] += alpha * aij * x[i]; /* symmetric: A[j][i] = A[i][j] */
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_symv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double alpha, const double *x,
                             double beta, double *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_D_E) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (mat->cols != n) {
        return FB_STATUS_INVALID_ARG;
    }
    double *vd = mat->val.vd;
    for (int i = 0; i < n; i++) {
        y[i] = beta * y[i];
    }
    for (int i = 0; i < n; i++) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
            int j = mat->col_ind[p];
            double aij = vd[p];
            y[i] += alpha * aij * x[j];
            if (i != j) {
                y[j] += alpha * aij * x[i];
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Symmetric SpMM: C := alpha * A_sym * B + beta * C
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float alpha, const float *B,
                             int ldB, float beta, float *C, int ldC) {
    if (!mat || !B || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (n_cols < 0 || mat->cols != n || ldB < n || ldC < n) {
        return FB_STATUS_INVALID_ARG;
    }
    float *vs = mat->val.vs;
    for (int j = 0; j < n_cols; j++) {
        for (int i = 0; i < n; i++) {
            C[(i) + (j)*ldC] = beta * C[(i) + (j)*ldC];
        }
    }
    for (int jc = 0; jc < n_cols; jc++) {
        for (int i = 0; i < n; i++) {
            for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
                int k = mat->col_ind[p];
                float aik = vs[p];
                C[(i) + (jc)*ldC] += alpha * aik * B[(k) + (jc)*ldB];
                if (i != k) {
                    C[(k) + (jc)*ldC] += alpha * aik * B[(i) + (jc)*ldB];
                }
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_symm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double alpha,
                             const double *B, int ldB, double beta, double *C, int ldC) {
    if (!mat || !B || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    if (n_cols < 0 || mat->cols != n || ldB < n || ldC < n) {
        return FB_STATUS_INVALID_ARG;
    }
    double *vd = mat->val.vd;
    for (int j = 0; j < n_cols; j++) {
        for (int i = 0; i < n; i++) {
            C[(i) + (j)*ldC] = beta * C[(i) + (j)*ldC];
        }
    }
    for (int jc = 0; jc < n_cols; jc++) {
        for (int i = 0; i < n; i++) {
            for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
                int k = mat->col_ind[p];
                double aik = vd[p];
                C[(i) + (jc)*ldC] += alpha * aik * B[(k) + (jc)*ldB];
                if (i != k) {
                    C[(k) + (jc)*ldC] += alpha * aik * B[(i) + (jc)*ldB];
                }
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Symmetric rank-k update: C := alpha * A * A^T + beta * C
 * A is m x k sparse (m rows in mat), C is m x m dense (column-major, ldC).
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, float alpha,
                             float beta, float *C, int ldC) {
    if (!A || !C || A->dtype != FB_DTYPE_S_E) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = 0;
    int inner = 0;
    if (op == FB_SPARSE_NON_TRANSPOSE) {
        n = A->rows;
        inner = A->cols;
    } else if (op == FB_SPARSE_TRANSPOSE || op == FB_SPARSE_CONJUGATE_TRANSPOSE) {
        n = A->cols;
        inner = A->rows;
    } else {
        return FB_STATUS_NOT_SUPPORTED;
    }
    if (ldC < n) {
        return FB_STATUS_INVALID_ARG;
    }
    /* Scale C by beta */
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            C[(i) + (j)*ldC] *= beta;
        }
    }
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            float dot = 0.0f;
            for (int k = 0; k < inner; ++k) {
                float lhs = 0.0f;
                float rhs = 0.0f;
                if (op == FB_SPARSE_NON_TRANSPOSE) {
                    lhs = sparse_s_get_value(A, i, k);
                    rhs = sparse_s_get_value(A, j, k);
                } else {
                    lhs = sparse_s_get_value(A, k, i);
                    rhs = sparse_s_get_value(A, k, j);
                }
                dot += lhs * rhs;
            }
            float val = alpha * dot;
            C[(i) + (j)*ldC] += val;
            if (i != j) {
                C[(j) + (i)*ldC] += val;
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_syrk(fb_sparse_mat_t *A, fb_sparse_fill_mode_t fill, fb_sparse_operation_t op, double alpha,
                             double beta, double *C, int ldC) {
    if (!A || !C || A->dtype != FB_DTYPE_D_E) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = 0;
    int inner = 0;
    if (op == FB_SPARSE_NON_TRANSPOSE) {
        n = A->rows;
        inner = A->cols;
    } else if (op == FB_SPARSE_TRANSPOSE || op == FB_SPARSE_CONJUGATE_TRANSPOSE) {
        n = A->cols;
        inner = A->rows;
    } else {
        return FB_STATUS_NOT_SUPPORTED;
    }
    if (ldC < n) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int j = 0; j < n; j++) {
        for (int i = 0; i < n; i++) {
            C[(i) + (j)*ldC] *= beta;
        }
    }
    for (int i = 0; i < n; i++) {
        for (int j = i; j < n; j++) {
            double dot = 0.0;
            for (int k = 0; k < inner; ++k) {
                double lhs = 0.0;
                double rhs = 0.0;
                if (op == FB_SPARSE_NON_TRANSPOSE) {
                    lhs = sparse_d_get_value(A, i, k);
                    rhs = sparse_d_get_value(A, j, k);
                } else {
                    lhs = sparse_d_get_value(A, k, i);
                    rhs = sparse_d_get_value(A, k, j);
                }
                dot += lhs * rhs;
            }
            double val = alpha * dot;
            C[(i) + (j)*ldC] += val;
            if (i != j) {
                C[(j) + (i)*ldC] += val;
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Symmetric rank-2k update: C := alpha*(A*B^T + B*A^T) + beta*C
 * A and B are m x k sparse; C is m x m dense, column-major.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, float alpha,
                              float beta, float *C, int ldC) {
    if (!A || !B || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    if (A->rows != B->rows || A->cols != B->cols) {
        return FB_STATUS_INVALID_ARG;
    }
    int m = A->rows;
    if (ldC < m) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int j = 0; j < m; j++) {
        for (int i = 0; i < m; i++) {
            C[(i) + (j)*ldC] *= beta;
        }
    }
    float *vs_A = A->val.vs;
    float *vs_B = B->val.vs;
    for (int i = 0; i < m; i++) {
        for (int j = i; j < m; j++) {
            /* dot_A_Bt = row_i(A) · row_j(B) */
            float dot_AB = 0.0f;
            for (int pi = A->row_ptr[i]; pi < A->row_ptr[i + 1]; pi++) {
                int col = A->col_ind[pi];
                for (int pj = B->row_ptr[j]; pj < B->row_ptr[j + 1]; pj++) {
                    if (B->col_ind[pj] == col) {
                        dot_AB += vs_A[pi] * vs_B[pj];
                        break;
                    }
                }
            }
            /* dot_B_At = row_i(B) · row_j(A) */
            float dot_BA = 0.0f;
            for (int pi = B->row_ptr[i]; pi < B->row_ptr[i + 1]; pi++) {
                int col = B->col_ind[pi];
                for (int pj = A->row_ptr[j]; pj < A->row_ptr[j + 1]; pj++) {
                    if (A->col_ind[pj] == col) {
                        dot_BA += vs_B[pi] * vs_A[pj];
                        break;
                    }
                }
            }
            float val = alpha * (dot_AB + dot_BA);
            C[(i) + (j)*ldC] += val;
            if (i != j) {
                C[(j) + (i)*ldC] += val;
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_syr2k(fb_sparse_mat_t *A, fb_sparse_mat_t *B, fb_sparse_fill_mode_t fill, double alpha,
                              double beta, double *C, int ldC) {
    if (!A || !B || !C) {
        return FB_STATUS_INVALID_ARG;
    }
    if (A->rows != B->rows || A->cols != B->cols) {
        return FB_STATUS_INVALID_ARG;
    }
    int m = A->rows;
    if (ldC < m) {
        return FB_STATUS_INVALID_ARG;
    }
    for (int j = 0; j < m; j++) {
        for (int i = 0; i < m; i++) {
            C[(i) + (j)*ldC] *= beta;
        }
    }
    double *vd_A = A->val.vd;
    double *vd_B = B->val.vd;
    for (int i = 0; i < m; i++) {
        for (int j = i; j < m; j++) {
            double dot_AB = 0.0;
            for (int pi = A->row_ptr[i]; pi < A->row_ptr[i + 1]; pi++) {
                int col = A->col_ind[pi];
                for (int pj = B->row_ptr[j]; pj < B->row_ptr[j + 1]; pj++) {
                    if (B->col_ind[pj] == col) {
                        dot_AB += vd_A[pi] * vd_B[pj];
                        break;
                    }
                }
            }
            double dot_BA = 0.0;
            for (int pi = B->row_ptr[i]; pi < B->row_ptr[i + 1]; pi++) {
                int col = B->col_ind[pi];
                for (int pj = A->row_ptr[j]; pj < A->row_ptr[j + 1]; pj++) {
                    if (A->col_ind[pj] == col) {
                        dot_BA += vd_B[pi] * vd_A[pj];
                        break;
                    }
                }
            }
            double val = alpha * (dot_AB + dot_BA);
            C[(i) + (j)*ldC] += val;
            if (i != j) {
                C[(j) + (i)*ldC] += val;
            }
        }
    }
    (void)fill;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Structured 2:4 sparsity helpers
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_structured_create_2_4(fb_sparse_mat_t **out, fb_sparse_mat_t *in) {
    /* Delegate to the generic prune implementation */
    if (!in || !out) {
        return FB_STATUS_INVALID_ARG;
    }
    if (in->dtype == (int)FB_DTYPE_S_E) {
        return fb_sparse_prune_to_2_4_s(out, in);
    } else if (in->dtype == (int)FB_DTYPE_D_E) {
        return fb_sparse_prune_to_2_4_d(out, in);
    }
    return FB_STATUS_NOT_SUPPORTED;
}

FBR_EXPORT float fb_sparse_structured_get_compression_ratio(fb_sparse_mat_t *mat) {
    (void)mat;
    /* 2:4 structured sparsity always achieves 50% compression */
    return 0.5f;
}

/* =========================================================================
 * Solver object API
 * Wraps iterative solver dispatch behind an opaque context object.
 * ========================================================================= */
struct fb_sparse_solver_ctx {
    fb_sparse_mat_t *A;
    int solver_type; /* 0=CG, 1=BICGSTAB, 2=GMRES, 3=BICG, 4=MINRES */
    double tol;
    int max_iter;
    int last_iters;
    double last_residual;
    /* Preconditioner (Jacobi only in reference) */
    fb_sparse_mat_t *precond_mat;
    int precond_type;
};

FBR_EXPORT fb_status_t fb_sparse_solver_init(fb_sparse_solver_ctx_t **ctx, fb_sparse_mat_t *A, int solver_type) {
    if (!ctx || !A) {
        return FB_STATUS_INVALID_ARG;
    }
    fb_sparse_solver_ctx_t *c = (fb_sparse_solver_ctx_t *)calloc(1, sizeof(*c));
    if (!c) {
        return FB_STATUS_ALLOC_FAILED;
    }
    c->A = A;
    c->solver_type = solver_type;
    c->tol = 1e-6;
    c->max_iter = 1000;
    *ctx = c;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_solver_set_tol(fb_sparse_solver_ctx_t *ctx, double tol) {
    if (!ctx) {
        return FB_STATUS_INVALID_ARG;
    }
    ctx->tol = tol;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_solver_set_maxiter(fb_sparse_solver_ctx_t *ctx, int max_iter) {
    if (!ctx) {
        return FB_STATUS_INVALID_ARG;
    }
    ctx->max_iter = max_iter;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_solver_set_precond(fb_sparse_solver_ctx_t *ctx, fb_sparse_mat_t *P, int precond_type) {
    if (!ctx) {
        return FB_STATUS_INVALID_ARG;
    }
    ctx->precond_mat = P;
    ctx->precond_type = precond_type;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_solver_solve(fb_sparse_solver_ctx_t *ctx, void *x, const void *b) {
    if (!ctx || !x || !b || !ctx->A) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = ctx->A->rows;
    int iters = 0;
    double residual = 0.0;
    fb_status_t status;
    int dtype = ctx->A->dtype;

    /* Dispatch to float/double solver based on matrix dtype */
    if (dtype == (int)FB_DTYPE_S_E) {
        float tol_f = (float)ctx->tol;
        switch (ctx->solver_type) {
        case 1:
            status = fb_sparse_bicgstab_s(ctx->A, n, (float *)x, (const float *)b, ctx->max_iter, tol_f, &iters, NULL);
            break;
        case 2:
            status = fb_sparse_gmres_s(ctx->A, n, 30, (float *)x, (const float *)b, ctx->max_iter, tol_f, &iters, NULL);
            break;
        default: /* CG */
            status = fb_sparse_cg_s(ctx->A, n, (float *)x, (const float *)b, ctx->max_iter, tol_f, &iters, NULL);
        }
    } else {
        switch (ctx->solver_type) {
        case 1:
            status = fb_sparse_bicgstab_d(ctx->A, n, (double *)x, (const double *)b, ctx->max_iter, ctx->tol, &iters,
                                          &residual);
            break;
        case 2:
            status = fb_sparse_gmres_d(ctx->A, n, 30, (double *)x, (const double *)b, ctx->max_iter, ctx->tol, &iters,
                                       &residual);
            break;
        default:
            status =
                fb_sparse_cg_d(ctx->A, n, (double *)x, (const double *)b, ctx->max_iter, ctx->tol, &iters, &residual);
        }
    }
    ctx->last_iters = iters;
    ctx->last_residual = residual;
    return status;
}

FBR_EXPORT fb_status_t fb_sparse_solver_get_iters(fb_sparse_solver_ctx_t *ctx, int *iters) {
    if (!ctx || !iters) {
        return FB_STATUS_INVALID_ARG;
    }
    *iters = ctx->last_iters;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_solver_get_residual(fb_sparse_solver_ctx_t *ctx, double *residual) {
    if (!ctx || !residual) {
        return FB_STATUS_INVALID_ARG;
    }
    *residual = ctx->last_residual;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_solver_destroy(fb_sparse_solver_ctx_t *ctx) {
    if (!ctx) {
        return FB_STATUS_INVALID_ARG;
    }
    free(ctx);
    return FB_STATUS_SUCCESS;
}
