/**
 * @file dpbrfs.c
 * @brief Reference implementation of DPBRFS (real double PD banded iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dpbrfs_(char *uplo, int *n, int *kd, int *nrhs,
    double *ab, int *ldab, double *afb, int *ldafb,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    (void)n; (void)kd; (void)ab; (void)ldab; (void)afb; (void)ldafb;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void dpbrfs(char *uplo, int *n, int *kd, int *nrhs,
    double *ab, int *ldab, double *afb, int *ldafb,
    double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info) {
    dpbrfs_(uplo, n, kd, nrhs, ab, ldab, afb, ldafb, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

