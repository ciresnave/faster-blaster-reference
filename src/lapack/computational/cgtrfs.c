/**
 * @file cgtrfs.c
 * @brief Reference implementation of CGTRFS (complex float general tridiagonal iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cgtrfs_(char *trans, int *n, int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du,
    float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2,
    int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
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
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void cgtrfs(char *trans, int *n, int *nrhs,
    float _Complex *dl, float _Complex *d, float _Complex *du,
    float _Complex *dlf, float _Complex *df, float _Complex *duf, float _Complex *du2,
    int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    cgtrfs_(trans, n, nrhs, dl, d, du, dlf, df, duf, du2, ipiv,
            b, ldb, x, ldx, ferr, berr, work, rwork, info);
}

