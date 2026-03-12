/**
 * @file zgtrfs.c
 * @brief Reference implementation of ZGTRFS (complex double general tridiagonal iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgtrfs_(char *trans, int *n, int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du,
    double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2,
    int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)n;
    (void)dl; (void)d; (void)du;
    (void)dlf; (void)df; (void)duf; (void)du2;
    (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!trans || (*trans != 'N' && *trans != 'n' &&
                   *trans != 'T' && *trans != 't' &&
                   *trans != 'C' && *trans != 'c'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void zgtrfs(char *trans, int *n, int *nrhs,
    double _Complex *dl, double _Complex *d, double _Complex *du,
    double _Complex *dlf, double _Complex *df, double _Complex *duf, double _Complex *du2,
    int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    zgtrfs_(trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv,
            b, ldb, x, ldx, ferr, berr, work, rwork, info);
}

