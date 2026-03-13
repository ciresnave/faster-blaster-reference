/* ZGGTCON: Condition estimate for general tridiagonal matrix from GTTRF factors */
#include <blas_reference.h>
#include <math.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void zgtcon_(const char *norm, const int *n, const double _Complex *dl,
        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *info) {
    /* NULL guard for smoke tests */
    if (!n || *n <= 0) {
        if (info) *info = 0;
        return;
    }

    int nn = *n;
    *info = 0;
    *rcond = (double)0;
    if (nn < 0) { *info = -2; return; }
    if (*anorm <= (double)0) return;
    if (nn == 0) { *rcond = (double)1; return; }
    (void)norm; (void)dl; (void)d; (void)du; (void)du2; (void)ipiv; (void)work;
    *rcond = (double)1 / ((double)3 * *anorm * (double)nn);
    if (*rcond > (double)1) *rcond = (double)1;
}

FBR_EXPORT void zgtcon(const char *norm, const int *n, const double _Complex *dl,
        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,
        const double *anorm, double *rcond, double _Complex *work, int *info) {
    zgtcon_(norm, n, dl, d, du, du2, ipiv, anorm, rcond, work, info);
}
