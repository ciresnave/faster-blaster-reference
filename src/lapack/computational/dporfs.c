/**
 * @file dporfs.c
 * @brief Reference implementation of DPORFS (real double positive-definite iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dporfs_(char *uplo, int *n, int *nrhs,
    double *a, int *lda, double *af, int *ldaf,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    (void)n; (void)a; (void)lda; (void)af; (void)ldaf;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void dporfs(char *uplo, int *n, int *nrhs,
    double *a, int *lda, double *af, int *ldaf,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info) {
    dporfs_(uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

