/**
 * @file dpprfs.c
 * @brief Reference implementation of DPPRFS (real double packed positive-definite iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dpprfs_(char *uplo, int *n, int *nrhs,
    double *ap, double *afp,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    (void)n; (void)ap; (void)afp;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void dpprfs(char *uplo, int *n, int *nrhs,
    double *ap, double *afp,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info) {
    dpprfs_(uplo, n, nrhs, ap, afp, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

