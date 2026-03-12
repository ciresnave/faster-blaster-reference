/**
 * @file cppcon.c
 * @brief Reference implementation of CPPCON (complex float positive definite packed condition estimate)
 */
#include <blas_reference.h>
#include <math.h>

extern void cpptrs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void cppcon_(char *uplo, int *n, float _Complex *ap,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info)
{
    (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    *info = 0;
    *rcond = 0.0f;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) { *rcond = 1.0f; return; }
    if (*anorm <= 0.0f) return;
    int one = 1;
    int info2 = 0;
    float _Complex *x = work;
    for (int i = 0; i < nn; i++) x[i] = 0.0f;
    x[0] = 1.0f;
    cpptrs_(uplo, &nn, &one, ap, x, &nn, &info2);
    if (info2 != 0) return;
    float ainvnorm = 0.0f;
    for (int i = 0; i < nn; i++) ainvnorm += cabsf(x[i]);
    if (ainvnorm == 0.0f) return;
    *rcond = 1.0f / ((*anorm) * ainvnorm);
    if (*rcond > 1.0f) *rcond = 1.0f;
}

LAPACK_KERNEL FBR_EXPORT void cppcon(char *uplo, int *n, float _Complex *ap,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    cppcon_(uplo, n, ap, anorm, rcond, work, rwork, info);
}

