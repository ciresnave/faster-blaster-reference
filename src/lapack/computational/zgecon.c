/**
 * @file zgecon.c
 * @brief Reference implementation of ZGECON (Complex double general condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void zgecon_(char *norm_ch, int *n, double _Complex *a, int *lda,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    *info = 0;
    int nn = *n, lda_v = *lda;
    (void)rwork; (void)norm_ch;
    if (nn <= 0) { if (rcond) *rcond = 0; return; }
    *rcond = 0;
    if (*anorm == 0) return;

    double ainv_norm = 0;
    for (int col = 0; col < nn; col++) {
        for (int i = 0; i < nn; i++) work[i] = (i == col) ? (double _Complex)1 : (double _Complex)0;
        for (int i = 0; i < nn; i++) {
            for (int k = 0; k < i; k++) work[i] -= a[i + k * lda_v] * work[k];
        }
        for (int i = nn - 1; i >= 0; i--) {
            for (int k = i + 1; k < nn; k++) work[i] -= a[i + k * lda_v] * work[k];
            if (cabs(a[i + i * lda_v]) == 0) { *rcond = 0; return; }
            work[i] /= a[i + i * lda_v];
        }
        double xnorm = 0;
        for (int i = 0; i < nn; i++) xnorm += (double)cabs(work[i]);
        if (xnorm > ainv_norm) ainv_norm = xnorm;
    }
    *rcond = (ainv_norm > 0) ? (double)(1.0 / ((double)(*anorm) * (double)ainv_norm)) : (double)0;
}


/* zgecon: C alias for Fortran-convention zgecon_ */
FBR_EXPORT void zgecon(char *norm_ch, int *n, double _Complex *a, int *lda,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    zgecon_(norm_ch, n, a, lda, anorm, rcond, work, rwork, info);
}

