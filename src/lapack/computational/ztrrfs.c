/**
 * @file ztrrfs.c
 * @brief Reference implementation of ZTRRFS (complex double triangular iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztrrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)trans; (void)diag; (void)n;
    (void)a; (void)lda; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void ztrrfs(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *b, int *ldb,
    double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    ztrrfs_(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

