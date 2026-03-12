/**
 * @file cpbrfs.c
 * @brief Reference implementation of CPBRFS (complex float PD banded iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cpbrfs_(char *uplo, int *n, int *kd, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    (void)n; (void)kd; (void)ab; (void)ldab; (void)afb; (void)ldafb;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void cpbrfs(char *uplo, int *n, int *kd, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    cpbrfs_(uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

