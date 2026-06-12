/**
 * @file zppcon.c
 * @brief Reference implementation of ZPPCON (complex double positive definite packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void zppcon_(char *uplo, int *n, double _Complex *ap,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info)
{
    (void)rwork;
    if (!n || !anorm || !rcond || !info) {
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
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0) {
        *info = -4;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0;
        return;
    }
    if (*anorm == 0.0 || !ap || !work) {
        return;
    }

    int one = 1;
    int info2 = 0;
    double _Complex *x = work;
    for (int i = 0; i < nn; i++) {
        x[i] = 0.0;
    }
    x[0] = 1.0;
    zpptrs_(uplo, &nn, &one, ap, x, &nn, &info2);
    if (info2 != 0) {
        return;
    }

    double ainvnorm = 0.0;
    for (int i = 0; i < nn; i++) {
        ainvnorm += cabs(x[i]);
    }
    if (ainvnorm == 0.0) {
        return;
    }

    *rcond = 1.0 / ((*anorm) * ainvnorm);
    if (*rcond > 1.0) {
        *rcond = 1.0;
    }
}

