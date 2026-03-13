/**
 * @file dgecon.c
 * @brief Reference implementation of DGECON (Double general condition estimate)
 *
 * Estimates the reciprocal condition number of a general matrix A (after LU factorization).
 * Uses direct column solves with L and U to estimate ||A^{-1}||.
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dgecon_(char *norm_ch, int *n, double *a, int *lda,
    double *anorm, double *rcond, double *work, int *iwork, int *info) {
    *info = 0;
    int nn = *n, lda_v = *lda;
    (void)iwork;
    if (nn <= 0) { if (rcond) *rcond = 0; return; }
    *rcond = 0;
    if (*anorm == 0) return;

    /* Estimate ||A^{-1}|| using the LU decomposition stored in a */
    /* Solve L*U*x = e_j for each unit basis vector */
    double ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (double)1 : (double)0;
        /* Forward solve L*y = e_col (L is unit lower triangular) */
        for (int i = 0; i < nn; i++) {
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }
        /* Backward solve U*x = y */
        for (int i = nn - 1; i >= 0; i--) {
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (a[i + i * lda_v] == 0) { *rcond = 0; return; }
            work[i] /= a[i + i * lda_v];
        }
        double xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (double)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (double)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : (double)0;
}

/* dgecon: C alias for Fortran-convention dgecon_ */
FBR_EXPORT void dgecon(char *norm_ch, int *n, double *a, int *lda,
    double *anorm, double *rcond, double *work, int *iwork, int *info) {
    dgecon_(norm_ch, n, a, lda, anorm, rcond, work, iwork, info);
}

