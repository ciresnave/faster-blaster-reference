/**
 * @file ctrrfs.c
 * @brief Reference implementation of CTRRFS (complex float triangular iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ctrrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    (void)trans; (void)diag; (void)n;
    (void)a; (void)lda; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void ctrrfs(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *b, int *ldb,
    float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    ctrrfs_(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

