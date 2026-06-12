/**
 * @file cppcon.c
 * @brief Reference implementation of CPPCON (complex float positive definite packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void cppcon_(char *uplo, int *n, float _Complex *ap,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info)
{
    (void)rwork;
    if (!n || !anorm || !rcond || !info) {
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
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (*anorm < 0.0F) {
        *info = -4;
        return;
    }
    if (nn == 0) {
        *rcond = 1.0F;
        return;
    }
    if (*anorm == 0.0F || !ap || !work) {
        return;
    }

    int one = 1;
    int info2 = 0;
    float _Complex *x = work;
    for (int i = 0; i < nn; i++) {
        x[i] = 0.0F;
    }
    x[0] = 1.0F;
    cpptrs_(uplo, &nn, &one, ap, x, &nn, &info2);
    if (info2 != 0) {
        return;
    }

    float ainvnorm = 0.0F;
    for (int i = 0; i < nn; i++) {
        ainvnorm += cabsf(x[i]);
    }
    if (ainvnorm == 0.0F) {
        return;
    }

    *rcond = 1.0F / ((*anorm) * ainvnorm);
    if (*rcond > 1.0F) {
        *rcond = 1.0F;
    }
}

