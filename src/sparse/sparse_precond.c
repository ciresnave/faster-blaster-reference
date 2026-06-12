/*
 * sparse_precond.c — Preconditioner utilities
 *
 * fb_sparse_precond_apply_{s,d}: Jacobi (diagonal) preconditioner
 *   Computes y := D^{-1} * x, where D is the diagonal of the matrix.
 *   If a diagonal element is zero, it is treated as 1 (no scaling).
 *
 * fb_sparse_prune_to_2_4_{s,d}: Structured 2:4 sparsity pruning
 *   For each group of 4 consecutive non-zeros in a row, keep the 2 with
 *   the largest absolute value; zero the other 2.  Returns a new sparse
 *   matrix (caller must fb_sparse_destroy it).
 */
#include "fb_sparse.h"
#include "complex_math_builtins.h"
#include <stdlib.h>
#include <string.h>

/* Internal struct (same layout as sparse_mat.c) */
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
 * Jacobi preconditioner: y[i] = x[i] / A[i][i]
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_precond_apply_s(fb_sparse_mat_t *mat, const float *x, float *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_S) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    /* Extract diagonal; initialise to 1 (identity) */
    float *diag = (float *)malloc(n * sizeof(float));
    if (!diag) {
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < n; ++i) {
        diag[i] = 1.0f;
    }
    for (int i = 0; i < n; ++i) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; ++p) {
            if (mat->col_ind[p] == i) {
                float d = mat->val.vs[p];
                diag[i] = (d != 0.0f) ? d : 1.0f;
                break;
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        y[i] = x[i] / diag[i];
    }
    free(diag);
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_precond_apply_d(fb_sparse_mat_t *mat, const double *x, double *y) {
    if (!mat || !x || !y || mat->dtype != FB_DTYPE_D) {
        return FB_STATUS_INVALID_ARG;
    }
    int n = mat->rows;
    double *diag = (double *)malloc(n * sizeof(double));
    if (!diag) {
        return FB_STATUS_ALLOC_FAILED;
    }
    for (int i = 0; i < n; ++i) {
        diag[i] = 1.0;
    }
    for (int i = 0; i < n; ++i) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; ++p) {
            if (mat->col_ind[p] == i) {
                double d = mat->val.vd[p];
                diag[i] = (d != 0.0) ? d : 1.0;
                break;
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        y[i] = x[i] / diag[i];
    }
    free(diag);
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * 2:4 sparsity pruning
 *
 * For each row, iterate its non-zeros in groups of 4 (by position in the
 * non-zero array, i.e., by p index within the row).  Keep the 2 entries
 * with the largest |value|; zero the other 2.
 *
 * Returns a new fb_sparse_mat_t with the pruned values and the same sparsity
 * pattern (zero entries are still stored as explicit zeros for simplicity).
 * A compact-form prune would also remove the zero entries from the pattern;
 * that can be done separately with a compress step if needed.
 * ========================================================================= */
static fb_status_t prune_to_2_4_generic(fb_sparse_mat_t *in, fb_sparse_mat_t **out,
                                        int dtype_check /* FB_DTYPE_S or FB_DTYPE_D */) {
    if (!in || !out) {
        return FB_STATUS_INVALID_ARG;
    }
    if (in->dtype != (fb_dtype_t)dtype_check) {
        return FB_STATUS_INVALID_ARG;
    }
    int rows = in->rows;
    int cols = in->cols;
    int nnz = in->nnz;

    /* Allocate output matrix structure */
    fb_sparse_mat_t *result = (fb_sparse_mat_t *)calloc(1, sizeof(fb_sparse_mat_t));
    if (!result) {
        return FB_STATUS_ALLOC_FAILED;
    }
    result->rows = rows;
    result->cols = cols;
    result->nnz = nnz;
    result->dtype = (fb_dtype_t)dtype_check;
    result->owns_data = 1;

    result->row_ptr = (int *)malloc((rows + 1) * sizeof(int));
    result->col_ind = (int *)malloc(nnz * sizeof(int));
    if (!result->row_ptr || !result->col_ind) {
        free(result->row_ptr);
        free(result->col_ind);
        free(result);
        return FB_STATUS_ALLOC_FAILED;
    }
    memcpy(result->row_ptr, in->row_ptr, (rows + 1) * sizeof(int));
    memcpy(result->col_ind, in->col_ind, nnz * sizeof(int));

    if (dtype_check == FB_DTYPE_S) {
        result->val.vs = (float *)malloc(nnz * sizeof(float));
        if (!result->val.vs) {
            free(result->row_ptr);
            free(result->col_ind);
            free(result);
            return FB_STATUS_ALLOC_FAILED;
        }
        memcpy(result->val.vs, in->val.vs, nnz * sizeof(float));

        /* Prune: iterate each row in groups of 4 non-zeros */
        for (int i = 0; i < rows; ++i) {
            int start = in->row_ptr[i];
            int end = in->row_ptr[i + 1];
            for (int g = start; g < end; g += 4) {
                int g_end = g + 4;
                if (g_end > end) {
                    g_end = end;
                }
                int count = g_end - g;
                if (count <= 2) {
                    continue; /* nothing to prune */
                }
                /* Find 2 indices with largest absolute value */
                int keep1 = g, keep2 = g + 1;
                float abs1 = fabsf(result->val.vs[g]);
                float abs2 = fabsf(result->val.vs[g + 1]);
                if (abs2 > abs1) {
                    int tmp = keep1;
                    keep1 = keep2;
                    keep2 = tmp;
                    float ftmp = abs1;
                    abs1 = abs2;
                    abs2 = ftmp;
                }
                for (int k = g + 2; k < g_end; ++k) {
                    float ak = fabsf(result->val.vs[k]);
                    if (ak > abs1) {
                        abs2 = abs1;
                        keep2 = keep1;
                        abs1 = ak;
                        keep1 = k;
                    } else if (ak > abs2) {
                        abs2 = ak;
                        keep2 = k;
                    }
                }
                /* Zero everything except keep1, keep2 */
                for (int k = g; k < g_end; ++k) {
                    if (k != keep1 && k != keep2) {
                        result->val.vs[k] = 0.0f;
                    }
                }
            }
        }
    } else {
        result->val.vd = (double *)malloc(nnz * sizeof(double));
        if (!result->val.vd) {
            free(result->row_ptr);
            free(result->col_ind);
            free(result);
            return FB_STATUS_ALLOC_FAILED;
        }
        memcpy(result->val.vd, in->val.vd, nnz * sizeof(double));

        for (int i = 0; i < rows; ++i) {
            int start = in->row_ptr[i];
            int end = in->row_ptr[i + 1];
            for (int g = start; g < end; g += 4) {
                int g_end = g + 4;
                if (g_end > end) {
                    g_end = end;
                }
                int count = g_end - g;
                if (count <= 2) {
                    continue;
                }
                int keep1 = g, keep2 = g + 1;
                double abs1 = fabs(result->val.vd[g]);
                double abs2 = fabs(result->val.vd[g + 1]);
                if (abs2 > abs1) {
                    int tmp = keep1;
                    keep1 = keep2;
                    keep2 = tmp;
                    double dtmp = abs1;
                    abs1 = abs2;
                    abs2 = dtmp;
                }
                for (int k = g + 2; k < g_end; ++k) {
                    double ak = fabs(result->val.vd[k]);
                    if (ak > abs1) {
                        abs2 = abs1;
                        keep2 = keep1;
                        abs1 = ak;
                        keep1 = k;
                    } else if (ak > abs2) {
                        abs2 = ak;
                        keep2 = k;
                    }
                }
                for (int k = g; k < g_end; ++k) {
                    if (k != keep1 && k != keep2) {
                        result->val.vd[k] = 0.0;
                    }
                }
            }
        }
    }

    *out = result;
    return FB_STATUS_SUCCESS;
}

FBR_EXPORT fb_status_t fb_sparse_prune_to_2_4_s(fb_sparse_mat_t **out, fb_sparse_mat_t *in) {
    return prune_to_2_4_generic(in, out, FB_DTYPE_S);
}

FBR_EXPORT fb_status_t fb_sparse_prune_to_2_4_d(fb_sparse_mat_t **out, fb_sparse_mat_t *in) {
    return prune_to_2_4_generic(in, out, FB_DTYPE_D);
}
