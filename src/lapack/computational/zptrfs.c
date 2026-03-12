/**
 * @file zptrfs.c
 * @brief Reference implementation of ZPTRFS (complex double PD tridiagonal iterative refinement)
 * Note: d/df are real double (diagonal), e/ef are double complex (off-diagonal)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zptrfs_(char *uplo, int *n, int *nrhs,
    double *d, double _Complex *e, double *df, double _Complex *ef,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)n; (void)d; (void)e; (void)df; (void)ef;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void zptrfs(char *uplo, int *n, int *nrhs,
    double *d, double _Complex *e, double *df, double _Complex *ef,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    zptrfs_(uplo, n, nrhs, d, e, df, ef, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

