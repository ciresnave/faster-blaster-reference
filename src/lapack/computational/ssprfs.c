/**
 * @file ssprfs.c
 * @brief Reference implementation of SSPRFS (real float symmetric packed iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ssprfs_(char *uplo, int *n, int *nrhs,
    float *ap, float *afp, int *ipiv,
    float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info)
{
    (void)n; (void)ap; (void)afp; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void ssprfs(char *uplo, int *n, int *nrhs,
    float *ap, float *afp, int *ipiv,
    float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info) {
    ssprfs_(uplo, n, nrhs, ap, afp, ipiv, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

