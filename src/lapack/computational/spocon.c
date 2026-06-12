/**
 * @file spocon.c
 * @brief Reference implementation of SPOCON (Single Cholesky condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void spocon_(char *uplo, int *n, float *a, int *lda,
    float *anorm, float *rcond, float *work, int *iwork, int *info) {
    (void)iwork;
    if (!n || !lda || !anorm || !rcond || !info) {
        if (info) {
            *info = 0;
        }
        if (rcond) {
            *rcond = 0.0F;
        }
        return;
    }

    *info = 0;
    *rcond = 0.0F;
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
    if (*anorm < 0.0F) {
        *info = -5;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm == 0.0F || !a || !work) {
        return;
    }

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    /* Estimate ||A^{-1}|| as max column of A^{-1} via Cholesky solve */
    float ainv_norm = 0.0F;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) {
            work[i] = (i == col) ? 1.0F : 0.0F;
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
        float xnorm = 0.0F;
        for (int i = 0; i < nn; i++) xnorm += (float)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0.0F) ? (float)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : 0.0F;
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}

