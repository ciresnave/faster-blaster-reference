/**
 * @file cgecon.c
 * @brief Reference implementation of CGECON (Complex single general condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void cgecon_(char *norm_ch, int *n, float _Complex *a, int *lda,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    *info = 0;
    int nn = *n, lda_v = *lda;
    (void)rwork; (void)norm_ch;
    if (nn <= 0) { if (rcond) *rcond = 0; return; }
    *rcond = 0;
    if (*anorm == 0) return;

    float ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (float _Complex)1 : (float _Complex)0;
        for (int i = 0; i < nn; i++) {
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }
        for (int i = nn - 1; i >= 0; i--) {
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (cabsf(a[i + i * lda_v]) == 0) { *rcond = 0; return; }
            work[i] /= a[i + i * lda_v];
        }
        float xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (float)cabsf(work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (float)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : (float)0;
}


/* cgecon: C alias for Fortran-convention cgecon_ */
FBR_EXPORT void cgecon(char *norm_ch, int *n, float _Complex *a, int *lda,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    cgecon_(norm_ch, n, a, lda, anorm, rcond, work, rwork, info);
}

