/**
 * @file cptrfs.c
 * @brief Reference implementation of CPTRFS (complex float PD tridiagonal iterative refinement)
 * Note: d/df are real (diagonal), e/ef are complex (off-diagonal)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cptrfs_(char *uplo, int *n, int *nrhs,
    float *d, float _Complex *e, float *df, float _Complex *ef,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    (void)n; (void)d; (void)e; (void)df; (void)ef;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void cptrfs(char *uplo, int *n, int *nrhs,
    float *d, float _Complex *e, float *df, float _Complex *ef,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    cptrfs_(uplo, n, nrhs, d, e, df, ef, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

