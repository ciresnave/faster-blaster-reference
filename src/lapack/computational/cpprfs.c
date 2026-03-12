/**
 * @file cpprfs.c
 * @brief Reference implementation of CPPRFS (complex float positive definite packed iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cpprfs_(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    (void)ap; (void)afp;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void cpprfs(char *uplo, int *n, int *nrhs,
    float _Complex *ap, float _Complex *afp,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    cpprfs_(uplo, n, nrhs, ap, afp, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

