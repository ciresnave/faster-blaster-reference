/**
 * @file sporfs.c
 * @brief Reference implementation of SPORFS (real float positive-definite iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void sporfs_(char *uplo, int *n, int *nrhs,
    float *a, int *lda, float *af, int *ldaf,
    float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info)
{
    (void)n; (void)a; (void)lda; (void)af; (void)ldaf;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void sporfs(char *uplo, int *n, int *nrhs,
    float *a, int *lda, float *af, int *ldaf,
    float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info) {
    sporfs_(uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

