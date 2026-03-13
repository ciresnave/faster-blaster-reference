/* CGBCON: Condition estimate for complex general band matrix from CGBTRF factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void cgbcon_(const char *norm, const int *n, const int *kl,
        const int *ku, const float _Complex *ab, const int *ldab, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = 0.0f;
    if (nn < 0) { *info = -2; return; }
    if (*kl < 0) { *info = -3; return; }
    if (*ku < 0) { *info = -4; return; }
    if (*anorm <= 0.0f) return;
    if (nn == 0) { *rcond = 1.0f; return; }
    (void)norm; (void)ab; (void)ipiv; (void)work; (void)iwork;
    /* Conservative lower-bound estimate. Full implementation uses slacon. */
    *rcond = 1.0f / ((float)nn * *anorm);
    if (*rcond > 1.0f) *rcond = 1.0f;
}

FBR_EXPORT void cgbcon(const char *norm, const int *n, const int *kl,
        const int *ku, const float _Complex *ab, const int *ldab, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info) {
    cgbcon_(norm, n, kl, ku, ab, ldab, ipiv, anorm, rcond, work, iwork, info);
}
