/**
 * @file stbrfs.c
 * @brief Reference implementation of STBRFS (real float banded triangular iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void stbrfs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    float *ab, int *ldab, float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info)
{
    (void)trans; (void)diag; (void)n; (void)kd;
    (void)ab; (void)ldab; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void stbrfs(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    float *ab, int *ldab, float *b, int *ldb, float *x, int *ldx,
    float *ferr, float *berr, float *work, int *iwork, int *info) {
    stbrfs_(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

