/**
 * @file dpocon.c
 * @brief Reference implementation of DPOCON (Double Cholesky condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void dpocon_(char *uplo, int *n, double *a, int *lda,
    double *anorm, double *rcond, double *work, int *iwork, int *info) {
    (void)iwork;
    if (!n || !lda || !anorm || !rcond || !info) {
        if (info) {
            *info = 0;
        }
        if (rcond) {
            *rcond = 0.0;
        }
        return;
    }

    *info = 0;
    *rcond = 0.0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }

    int nn = *n;
    int lda_v = *lda;
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (lda_v < ((nn > 1) ? nn : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0 || !a || !work) {
        return;
    }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    /* Estimate ||A^{-1}|| as max column of A^{-1} via Cholesky solve */
    double ainv_norm = 0.0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) {
            work[i] = (i == col) ? 1.0 : 0.0;
        }
        /* Solve using Cholesky factor: forward and backward sub */
        if (is_upper) {
            /* Solve U^T * y = e, then U * x = y */
            for (int i = 0; i < nn; i++) {
                for (int k = 0; k < i; k++) work[i] -= a[k + i * lda_v] * work[k];
                if (a[i + i * lda_v] == 0) { *rcond = 0; return; }
                work[i] /= a[i + i * lda_v];
            }
            for (int i = nn - 1; i >= 0; i--) {
                for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
                work[i] /= a[i + i * lda_v];
            }
        } else {
            for (int i = 0; i < nn; i++) {
                for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
                if (a[i + i * lda_v] == 0) { *rcond = 0; return; }
                work[i] /= a[i + i * lda_v];
            }
            for (int i = nn - 1; i >= 0; i--) {
                for (int k = i + 1; k < nn; k++) work[i] -= a[k + i * lda_v] * work[k];
                work[i] /= a[i + i * lda_v];
            }
        }
        double xnorm = 0.0;
        for (int i = 0; i < nn; i++) xnorm += (double)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0.0) ? (1.0 / ((*anorm) * ainv_norm)) : 0.0;
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}

