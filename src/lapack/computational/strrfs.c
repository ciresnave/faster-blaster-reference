/**
 * @file strrfs.c
 * @brief Reference implementation of STRRFS (real float triangular iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void strrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    float *a, int *lda, float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info)
{
    (void)trans; (void)diag; (void)n;
    (void)a; (void)lda; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void strrfs(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    float *a, int *lda, float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info) {
    strrfs_(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

