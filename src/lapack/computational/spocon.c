/**
 * @file spocon.c
 * @brief Reference implementation of SPOCON (Single Cholesky condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void spocon_(char *uplo, int *n, float *a, int *lda,
    float *anorm, float *rcond, float *work, int *iwork, int *info) {
    *info = 0;
    int nn = *n, lda_v = *lda;
    (void)iwork; (void)work;
    if (nn <= 0) { if (rcond) *rcond = 0; return; }
    *rcond = 0;
    if (*anorm == 0) return;

    int is_upper = (*uplo == 'U' || *uplo == 'u');
    /* Estimate ||A^{-1}|| as max column of A^{-1} via Cholesky solve */
    float ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (float)1 : (float)0;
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
        float xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (float)fabs((double)work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (float)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : (float)0;
}

/* spocon: C alias for Fortran-convention spocon_ */
FBR_EXPORT void spocon(char *uplo, int *n, float *a, int *lda,
    float *anorm, float *rcond, float *work, int *iwork, int *info) {
    spocon_(uplo, n, a, lda, anorm, rcond, work, iwork, info);
}

