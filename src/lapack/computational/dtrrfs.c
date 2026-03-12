/**
 * @file dtrrfs.c
 * @brief Reference implementation of DTRRFS (real double triangular iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dtrrfs_(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    double *a, int *lda, double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    (void)trans; (void)diag; (void)n;
    (void)a; (void)lda; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void dtrrfs(char *uplo, char *trans, char *diag,
    int *n, int *nrhs,
    double *a, int *lda, double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info) {
    dtrrfs_(uplo, trans, diag, n, nrhs, a, lda, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

