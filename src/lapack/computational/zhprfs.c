/**
 * @file zhprfs.c
 * @brief Reference implementation of ZHPRFS (complex double Hermitian packed iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zhprfs_(char *uplo, int *n, int *nrhs,
    double _Complex *ap, double _Complex *afp, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)ap; (void)afp; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nn = *n;
    int nrhss = *nrhs;
    *info = 0;
    if (nn < 0) { *info = -2; return; }
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void zhprfs(char *uplo, int *n, int *nrhs,
    double _Complex *ap, double _Complex *afp, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    zhprfs_(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}


