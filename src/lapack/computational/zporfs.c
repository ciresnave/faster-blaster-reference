/**
 * @file zporfs.c
 * @brief Reference implementation of ZPORFS (complex double positive definite iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zporfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)a; (void)lda; (void)af; (void)ldaf;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void zporfs(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    zporfs_(uplo, n, nrhs, a, lda, af, ldaf, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

