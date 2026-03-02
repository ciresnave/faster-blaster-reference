/*
 * sparse_hermitian.c — Hermitian sparse matrix operations
 *
 * For a Hermitian matrix A stored in CSR using only the LOWER or UPPER triangle
 * (fill-mode hint), the effective entry A[j][i] = conj(A[i][j]) for i != j.
 *
 * SpHMV: y := alpha * A_h * x + beta * y
 * SpHMM: C := alpha * A_h * B + beta * C  (dense B, C, column-major)
 *
 * Reference implementation: full symmetry expansion for correctness.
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
 * SpHMV — complex single precision
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, float _Complex alpha,
                              const float _Complex *x, float _Complex beta, float _Complex *y) {
    if (!mat || !x || !y)
        return FB_STATUS_INVALID_ARG;
    int n = mat->rows;
    if (mat->cols != n)
        return FB_STATUS_INVALID_ARG; /* must be square */
    float _Complex *vc = mat->val.vc;

    /* Scale y by beta first */
    for (int i = 0; i < n; i++)
        y[i] = beta * y[i];

    /* Accumulate A_hermitian * x.
     * The matrix stores either lower or upper triangle; we use both halves
     * via conjugate symmetry A[j][i] = conj(A[i][j]). */
    for (int i = 0; i < n; i++) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
            int j = mat->col_ind[p];
            float _Complex aij = vc[p];
            y[i] += alpha * aij * x[j];
            if (i != j)
                y[j] += alpha * conjf(aij) * x[i]; /* conjugate symmetric part */
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * SpHMV — complex double precision
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_z_hermv(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, double _Complex alpha,
                              const double _Complex *x, double _Complex beta, double _Complex *y) {
    if (!mat || !x || !y)
        return FB_STATUS_INVALID_ARG;
    int n = mat->rows;
    if (mat->cols != n)
        return FB_STATUS_INVALID_ARG;
    double _Complex *vz = mat->val.vz;

    for (int i = 0; i < n; i++)
        y[i] = beta * y[i];

    for (int i = 0; i < n; i++) {
        for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
            int j = mat->col_ind[p];
            double _Complex aij = vz[p];
            y[i] += alpha * aij * x[j];
            if (i != j)
                y[j] += alpha * conj(aij) * x[i];
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * SpHMM — complex single precision (dense B/C, column-major)
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_c_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, float _Complex alpha,
                              const float _Complex *B, int ldB, float _Complex beta, float _Complex *C, int ldC) {
    if (!mat || !B || !C)
        return FB_STATUS_INVALID_ARG;
    int n = mat->rows;

    /* Scale C by beta */
    for (int j = 0; j < n_cols; j++)
        for (int i = 0; i < n; i++)
            C[i + j * ldC] = beta * C[i + j * ldC];

    /* Loop over columns of B/C and apply SpHMV logic */
    float _Complex *vc = mat->val.vc;
    for (int jc = 0; jc < n_cols; jc++) {
        const float _Complex *bj = B + jc * ldB;
        float _Complex *cj = C + jc * ldC;
        for (int i = 0; i < n; i++) {
            for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
                int k = mat->col_ind[p];
                float _Complex aik = vc[p];
                cj[i] += alpha * aik * bj[k];
                if (i != k)
                    cj[k] += alpha * conjf(aik) * bj[i];
            }
        }
    }
    return FB_STATUS_SUCCESS;
}

/* =========================================================================
 * SpHMM — complex double precision
 * ========================================================================= */
FBR_EXPORT fb_status_t fb_sparse_z_hermm(fb_sparse_mat_t *mat, fb_sparse_fill_mode_t fill, int n_cols, double _Complex alpha,
                              const double _Complex *B, int ldB, double _Complex beta, double _Complex *C, int ldC) {
    if (!mat || !B || !C)
        return FB_STATUS_INVALID_ARG;
    int n = mat->rows;

    for (int j = 0; j < n_cols; j++)
        for (int i = 0; i < n; i++)
            C[i + j * ldC] = beta * C[i + j * ldC];

    double _Complex *vz = mat->val.vz;
    for (int jc = 0; jc < n_cols; jc++) {
        const double _Complex *bj = B + jc * ldB;
        double _Complex *cj = C + jc * ldC;
        for (int i = 0; i < n; i++) {
            for (int p = mat->row_ptr[i]; p < mat->row_ptr[i + 1]; p++) {
                int k = mat->col_ind[p];
                double _Complex aik = vz[p];
                cj[i] += alpha * aik * bj[k];
                if (i != k)
                    cj[k] += alpha * conj(aik) * bj[i];
            }
        }
    }
    return FB_STATUS_SUCCESS;
}
