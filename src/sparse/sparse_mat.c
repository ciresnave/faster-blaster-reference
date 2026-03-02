/*
 * sparse_mat.c — fb_sparse_mat_t construction, hints, optimize, destroy
 *
 * Internal representation: CSR (any format input is converted to CSR).
 * Precision stored in union fields; format tag kept for export roundtrip.
 */
#include "fb_sparse.h"
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Internal structure
 * ========================================================================= */
typedef enum { FB_DTYPE_S, FB_DTYPE_D, FB_DTYPE_C, FB_DTYPE_Z } fb_dtype_t;

struct fb_sparse_mat {
    int rows, cols, nnz;
    fb_dtype_t dtype;

    /* CSR storage */
    int *row_ptr; /* length rows+1 */
    int *col_ind; /* length nnz */
    union {
        float *vs;
        double *vd;
        float _Complex *vc;
        double _Complex *vz;
    } val;

    int owns_data; /* 1 if we malloc'd the arrays ourselves */
};

/* =========================================================================
 * CSR creation helpers
 * ========================================================================= */
static fb_sparse_mat_t *alloc_mat(int rows, int cols, int nnz, fb_dtype_t dtype, int *row_ptr, int *col_ind,
                                  void *values, int owns) {
    fb_sparse_mat_t *m = (fb_sparse_mat_t *)calloc(1, sizeof *m);
    if (!m)
        return NULL;
    m->rows = rows;
    m->cols = cols;
    m->nnz = nnz;
    m->dtype = dtype;
    m->row_ptr = row_ptr;
    m->col_ind = col_ind;
    m->owns_data = owns;
    switch (dtype) {
    case FB_DTYPE_S:
        m->val.vs = (float *)values;
        break;
    case FB_DTYPE_D:
        m->val.vd = (double *)values;
        break;
    case FB_DTYPE_C:
        m->val.vc = (float _Complex *)values;
        break;
    case FB_DTYPE_Z:
        m->val.vz = (double _Complex *)values;
        break;
    }
    return m;
}

/* =========================================================================
 * COO → CSR conversion
 * ========================================================================= */
static void coo_to_csr(int rows, int nnz, const int *row_ind, int *row_ptr_out) {
    /* Count entries per row */
    memset(row_ptr_out, 0, (rows + 1) * sizeof(int));
    for (int i = 0; i < nnz; ++i)
        row_ptr_out[row_ind[i] + 1]++;
    for (int r = 0; r < rows; ++r)
        row_ptr_out[r + 1] += row_ptr_out[r];
}

/* =========================================================================
 * Public: Create from CSR (no copy — user owns arrays)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   float *values) {
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_S, row_ptr, col_ind, values, 0);
    if (!m)
        return FB_STATUS_ALLOC_FAILED;
    *mat = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_d_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   double *values) {
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_D, row_ptr, col_ind, values, 0);
    if (!m)
        return FB_STATUS_ALLOC_FAILED;
    *mat = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_c_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   float _Complex *values) {
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_C, row_ptr, col_ind, values, 0);
    if (!m)
        return FB_STATUS_ALLOC_FAILED;
    *mat = m;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_z_create_csr(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ptr, int *col_ind,
                                   double _Complex *values) {
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_Z, row_ptr, col_ind, values, 0);
    if (!m)
        return FB_STATUS_ALLOC_FAILED;
    *mat = m;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Public: Create from COO (we convert to CSR, owns copy of data)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   float *values) {
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(nnz * sizeof(int));
    float *v = (float *)malloc(nnz * sizeof(float));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }

    coo_to_csr(rows, nnz, row_ind, rp);
    /* Fill col_ind and values in CSR order */
    int *cnt = (int *)calloc(rows, sizeof(int));
    if (!cnt) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < nnz; ++i) {
        int r = row_ind[i];
        int pos = rp[r] + cnt[r]++;
        ci[pos] = col_ind[i];
        v[pos] = values[i];
    }
    free(cnt);

    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_S, rp, ci, v, 1);
    if (!m) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *mat = m;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   double *values) {
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(nnz * sizeof(int));
    double *v = (double *)malloc(nnz * sizeof(double));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    coo_to_csr(rows, nnz, row_ind, rp);
    int *cnt = (int *)calloc(rows, sizeof(int));
    if (!cnt) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < nnz; ++i) {
        int r = row_ind[i], pos = rp[r] + cnt[r]++;
        ci[pos] = col_ind[i];
        v[pos] = values[i];
    }
    free(cnt);
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_D, rp, ci, v, 1);
    if (!m) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *mat = m;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_c_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   float _Complex *values) {
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(nnz * sizeof(int));
    float _Complex *v = (float _Complex *)malloc(nnz * sizeof(float _Complex));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    coo_to_csr(rows, nnz, row_ind, rp);
    int *cnt = (int *)calloc(rows, sizeof(int));
    if (!cnt) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < nnz; ++i) {
        int r = row_ind[i], pos = rp[r] + cnt[r]++;
        ci[pos] = col_ind[i];
        v[pos] = values[i];
    }
    free(cnt);
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_C, rp, ci, v, 1);
    if (!m) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *mat = m;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_z_create_coo(fb_sparse_mat_t **mat, int rows, int cols, int nnz, int *row_ind, int *col_ind,
                                   double _Complex *values) {
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(nnz * sizeof(int));
    double _Complex *v = (double _Complex *)malloc(nnz * sizeof(double _Complex));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    coo_to_csr(rows, nnz, row_ind, rp);
    int *cnt = (int *)calloc(rows, sizeof(int));
    if (!cnt) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < nnz; ++i) {
        int r = row_ind[i], pos = rp[r] + cnt[r]++;
        ci[pos] = col_ind[i];
        v[pos] = values[i];
    }
    free(cnt);
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_Z, rp, ci, v, 1);
    if (!m) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *mat = m;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * BSR creation (convert to flat CSR of scalar entries)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_s_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, float *values) {
    int rows = block_rows * block_size;
    int cols = block_cols * block_size;
    int nnz = nnzb * block_size * block_size;
    /* Allocate scalar CSR */
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(nnz * sizeof(int));
    float *v = (float *)malloc(nnz * sizeof(float));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    /* Expand BSR → scalar CSR */
    int bs2 = block_size * block_size;
    for (int br = 0; br <= block_rows; ++br)
        rp[br * block_size] = 0;
    int entry = 0;
    for (int br = 0; br < block_rows; ++br) {
        for (int lr = 0; lr < block_size; ++lr) {
            rp[br * block_size + lr] = entry;
            for (int bp = row_ptr[br]; bp < row_ptr[br + 1]; ++bp) {
                int bc = col_ind[bp];
                for (int lc = 0; lc < block_size; ++lc) {
                    ci[entry] = bc * block_size + lc;
                    v[entry++] = values[bp * bs2 + lr * block_size + lc];
                }
            }
        }
    }
    rp[rows] = entry;
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_S, rp, ci, v, 1);
    if (!m) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *mat = m;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_d_create_bsr(fb_sparse_mat_t **mat, int block_rows, int block_cols, int nnzb, int block_size,
                                   int *row_ptr, int *col_ind, double *values) {
    int rows = block_rows * block_size;
    int cols = block_cols * block_size;
    int nnz = nnzb * block_size * block_size;
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(nnz * sizeof(int));
    double *v = (double *)malloc(nnz * sizeof(double));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    int bs2 = block_size * block_size;
    int entry = 0;
    for (int br = 0; br < block_rows; ++br) {
        for (int lr = 0; lr < block_size; ++lr) {
            rp[br * block_size + lr] = entry;
            for (int bp = row_ptr[br]; bp < row_ptr[br + 1]; ++bp) {
                int bc = col_ind[bp];
                for (int lc = 0; lc < block_size; ++lc) {
                    ci[entry] = bc * block_size + lc;
                    v[entry++] = values[bp * bs2 + lr * block_size + lc];
                }
            }
        }
    }
    rp[rows] = entry;
    fb_sparse_mat_t *m = alloc_mat(rows, cols, nnz, FB_DTYPE_D, rp, ci, v, 1);
    if (!m) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *mat = m;
    return FB_STATUS_SUCCESS;
    (void)block_cols;
}

/* =========================================================================
 * Hints and optimize (no-ops for reference)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_set_mv_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int expected_calls) {
    (void)mat;
    (void)op;
    (void)expected_calls;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_set_mm_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, int n_cols, int expected_calls) {
    (void)mat;
    (void)op;
    (void)n_cols;
    (void)expected_calls;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_set_sv_hint(fb_sparse_mat_t *mat, fb_sparse_operation_t op, fb_sparse_fill_mode_t fill,
                                  fb_sparse_diag_type_t diag, int expected_calls) {
    (void)mat;
    (void)op;
    (void)fill;
    (void)diag;
    (void)expected_calls;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_optimize(fb_sparse_mat_t *mat) {
    if (!mat)
        return FB_STATUS_INVALID_ARG;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Export CSR
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_export_csr_s(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                                   float **values) {
    if (!mat || mat->dtype != FB_DTYPE_S)
        return FB_STATUS_INVALID_ARG;
    *rows = mat->rows;
    *cols = mat->cols;
    *nnz = mat->nnz;
    *row_ptr = mat->row_ptr;
    *col_ind = mat->col_ind;
    *values = mat->val.vs;
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_export_csr_d(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                                   double **values) {
    if (!mat || mat->dtype != FB_DTYPE_D)
        return FB_STATUS_INVALID_ARG;
    *rows = mat->rows;
    *cols = mat->cols;
    *nnz = mat->nnz;
    *row_ptr = mat->row_ptr;
    *col_ind = mat->col_ind;
    *values = mat->val.vd;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Utility: COO→CSR / CSR→COO
 * =========================================================================
 */
FBR_EXPORT fb_status_t fb_sparse_coo_to_csr(int rows, int nnz, const int *row_ind, const int *col_ind, int *row_ptr_out) {
    (void)col_ind;
    memset(row_ptr_out, 0, (rows + 1) * sizeof(int));
    for (int i = 0; i < nnz; ++i)
        row_ptr_out[row_ind[i] + 1]++;
    for (int r = 0; r < rows; ++r)
        row_ptr_out[r + 1] += row_ptr_out[r];
    return FB_STATUS_SUCCESS;
}
FBR_EXPORT fb_status_t fb_sparse_csr_to_coo(int rows, const int *row_ptr, int nnz, int *row_ind_out) {
    for (int r = 0; r < rows; ++r)
        for (int p = row_ptr[r]; p < row_ptr[r + 1]; ++p)
            row_ind_out[p] = r;
    (void)nnz;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Properties: get size and format
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_get_size(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz) {
    if (!mat || !rows || !cols || !nnz)
        return FB_STATUS_INVALID_ARG;
    *rows = mat->rows;
    *cols = mat->cols;
    *nnz = mat->nnz;
    return FB_STATUS_SUCCESS;
}

/* Returns one of FB_SPARSE_FORMAT_CSR / _COO / _BSR.
 * Reference impl stores everything as CSR internally. */
FBR_EXPORT fb_status_t fb_sparse_get_format(fb_sparse_mat_t *mat, int *format_out) {
    if (!mat || !format_out)
        return FB_STATUS_INVALID_ARG;
    *format_out = 0; /* 0 = CSR (reference impl always uses CSR internally) */
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Generic export: copies scalar arrays to user-owned buffers.
 * Works for s/d dtypes; returns INVALID_ARG for complex.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_export(fb_sparse_mat_t *mat, int *rows, int *cols, int *nnz, int **row_ptr, int **col_ind,
                             void **values) {
    if (!mat)
        return FB_STATUS_INVALID_ARG;
    *rows = mat->rows;
    *cols = mat->cols;
    *nnz = mat->nnz;
    *row_ptr = mat->row_ptr;
    *col_ind = mat->col_ind;
    switch (mat->dtype) {
    case FB_DTYPE_S:
        *values = mat->val.vs;
        break;
    case FB_DTYPE_D:
        *values = mat->val.vd;
        break;
    case FB_DTYPE_C:
        *values = mat->val.vc;
        break;
    case FB_DTYPE_Z:
        *values = mat->val.vz;
        break;
    default:
        return FB_STATUS_INVALID_ARG;
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Sparse matrix addition: C = alpha*A + beta*B  (CSR, same pattern)
 * Reference: O(nnz_A + nnz_B) per row, allocates output.
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_add_s(fb_sparse_mat_t **C_out, float alpha, fb_sparse_mat_t *A, float beta, fb_sparse_mat_t *B) {
    if (!A || !B || !C_out)
        return FB_STATUS_INVALID_ARG;
    if (A->rows != B->rows || A->cols != B->cols)
        return FB_STATUS_INVALID_ARG;
    if (A->dtype != FB_DTYPE_S || B->dtype != FB_DTYPE_S)
        return FB_STATUS_INVALID_ARG;

    int rows = A->rows, cols = A->cols;
    /* Upper bound: nnz_C ≤ nnz_A + nnz_B */
    int max_nnz = A->nnz + B->nnz;
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(max_nnz * sizeof(int));
    float *v = (float *)malloc(max_nnz * sizeof(float));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }

    int nnz = 0;
    rp[0] = 0;
    for (int r = 0; r < rows; r++) {
        int ia = A->row_ptr[r], ea = A->row_ptr[r + 1];
        int ib = B->row_ptr[r], eb = B->row_ptr[r + 1];
        while (ia < ea || ib < eb) {
            int ca = (ia < ea) ? A->col_ind[ia] : cols;
            int cb = (ib < eb) ? B->col_ind[ib] : cols;
            float val;
            int col;
            if (ca < cb) {
                col = ca;
                val = alpha * A->val.vs[ia++];
            } else if (cb < ca) {
                col = cb;
                val = beta * B->val.vs[ib++];
            } else {
                col = ca;
                val = alpha * A->val.vs[ia++] + beta * B->val.vs[ib++];
            }
            if (val != 0.0f) {
                ci[nnz] = col;
                v[nnz++] = val;
            }
        }
        rp[r + 1] = nnz;
    }
    fb_sparse_mat_t *C = alloc_mat(rows, cols, nnz, FB_DTYPE_S, rp, ci, v, 1);
    if (!C) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *C_out = C;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_add_d(fb_sparse_mat_t **C_out, double alpha, fb_sparse_mat_t *A, double beta,
                            fb_sparse_mat_t *B) {
    if (!A || !B || !C_out)
        return FB_STATUS_INVALID_ARG;
    if (A->rows != B->rows || A->cols != B->cols)
        return FB_STATUS_INVALID_ARG;
    if (A->dtype != FB_DTYPE_D || B->dtype != FB_DTYPE_D)
        return FB_STATUS_INVALID_ARG;

    int rows = A->rows, cols = A->cols;
    int max_nnz = A->nnz + B->nnz;
    int *rp = (int *)malloc((rows + 1) * sizeof(int));
    int *ci = (int *)malloc(max_nnz * sizeof(int));
    double *v = (double *)malloc(max_nnz * sizeof(double));
    if (!rp || !ci || !v) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }

    int nnz = 0;
    rp[0] = 0;
    for (int r = 0; r < rows; r++) {
        int ia = A->row_ptr[r], ea = A->row_ptr[r + 1];
        int ib = B->row_ptr[r], eb = B->row_ptr[r + 1];
        while (ia < ea || ib < eb) {
            int ca = (ia < ea) ? A->col_ind[ia] : cols;
            int cb = (ib < eb) ? B->col_ind[ib] : cols;
            double val;
            int col;
            if (ca < cb) {
                col = ca;
                val = alpha * A->val.vd[ia++];
            } else if (cb < ca) {
                col = cb;
                val = beta * B->val.vd[ib++];
            } else {
                col = ca;
                val = alpha * A->val.vd[ia++] + beta * B->val.vd[ib++];
            }
            if (val != 0.0) {
                ci[nnz] = col;
                v[nnz++] = val;
            }
        }
        rp[r + 1] = nnz;
    }
    fb_sparse_mat_t *C = alloc_mat(rows, cols, nnz, FB_DTYPE_D, rp, ci, v, 1);
    if (!C) {
        free(rp);
        free(ci);
        free(v);
        return FB_STATUS_ALLOC_FAILED;
    }
    *C_out = C;
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * Destroy
 * ========================================================================= */
FBR_EXPORT void fb_sparse_destroy(fb_sparse_mat_t *mat) {
    if (!mat)
        if (mat->owns_data) {
            free(mat->row_ptr);
            free(mat->col_ind);
            switch (mat->dtype) {
            case FB_DTYPE_S:
                free(mat->val.vs);
                break;
            case FB_DTYPE_D:
                free(mat->val.vd);
                break;
            case FB_DTYPE_C:
                free(mat->val.vc);
                break;
            case FB_DTYPE_Z:
                free(mat->val.vz);
                break;
            }
        }
    free(mat);
}
