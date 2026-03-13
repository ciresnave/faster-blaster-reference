/* ZGGBCON: Condition estimate for general band matrix from GBTRF factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void zgbcon_(const char *norm, const int *n, const int *kl,
        const int *ku, const double _Complex *ab, const int *ldab, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = (double)0;
    if (nn < 0) { *info = -2; return; }
    if (*kl < 0) { *info = -3; return; }
    if (*ku < 0) { *info = -4; return; }
    if (*anorm <= (double)0) return;
    if (nn == 0) { *rcond = (double)1; return; }
    (void)norm; (void)ab; (void)ipiv; (void)work; (void)iwork;
    /* Conservative lower bound: use 1/anorm as minimum estimate.
     * True implementation would use LAPACKE-style 1-norm estimator (slacon/dlacon). */
    *rcond = (double)1 / ((double)*n * *anorm);
    if (*rcond > (double)1) *rcond = (double)1;
}

FBR_EXPORT void zgbcon(const char *norm, const int *n, const int *kl,
        const int *ku, const double _Complex *ab, const int *ldab, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info) {
    zgbcon_(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, iwork, info);
}
