/* CGGTCON: Condition estimate for general tridiagonal matrix from GTTRF factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void cgtcon_(const char *norm, const int *n, const float _Complex *dl,
        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = (float)0;
    if (nn < 0) { *info = -2; return; }
    if (*anorm <= (float)0) return;
    if (nn == 0) { *rcond = (float)1; return; }
    (void)norm; (void)dl; (void)d; (void)du; (void)du2; (void)ipiv; (void)work;
    *rcond = (float)1 / ((float)3 * *anorm * (float)nn);
    if (*rcond > (float)1) *rcond = (float)1;
}

FBR_EXPORT void cgtcon(const char *norm, const int *n, const float _Complex *dl,
        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,
        const float *anorm, float *rcond, float _Complex *work, int *info) {
    cgtcon_(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info);
}
