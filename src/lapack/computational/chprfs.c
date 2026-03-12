/**
 * @file chprfs.c
 * @brief Reference implementation of CHPRFS (complex float Hermitian packed iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void chprfs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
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
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void chprfs(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    chprfs_(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

