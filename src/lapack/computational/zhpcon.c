/**
 * @file zhpcon.c
 * @brief Reference implementation of ZHPCON (complex double Hermitian packed condition estimate)
 */
#include <blas_reference.h>
#include <stdlib.h>
#include <math.h>

extern void zhptrs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, int *ipiv,
    double _Complex *b, int *ldb, int *info);

LAPACK_KERNEL FBR_EXPORT void zhpcon_(char *uplo, int *n, double _Complex *ap, int *ipiv,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info)
{
    (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    *info = 0;
    *rcond = 0.0;
    if (nn < 0) { *info = -2; return; }
    if (nn == 0) { *rcond = 1.0; return; }
    if (*anorm <= 0.0) return;
    int one = 1;
    int info2 = 0;
    double _Complex *x = work;
    for (int i = 0; i < nn; i++) x[i] = 0.0;
    x[0] = 1.0;
    zhptrs_(uplo, &nn, &one, ap, ipiv, x, &nn, &info2);
    if (info2 != 0) return;
    double ainvnorm = 0.0;
    for (int i = 0; i < nn; i++) ainvnorm += cabs(x[i]);
    if (ainvnorm == 0.0) return;
    *rcond = 1.0 / ((*anorm) * ainvnorm);
    if (*rcond > 1.0) *rcond = 1.0;
}

LAPACK_KERNEL FBR_EXPORT void zhpcon(char *uplo, int *n, double _Complex *ap, int *ipiv,
    double *anorm, double *rcond, double _Complex *work, double *rwork, int *info) {
    zhpcon_(uplo, n, ap, ipiv, anorm, rcond, work, rwork, info);
}

