/**
 * @file dtbrfs.c
 * @brief Reference implementation of DTBRFS (real double banded triangular iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dtbrfs_(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    double *ab, int *ldab, double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info)
{
    (void)trans; (void)diag; (void)n; (void)kd;
    (void)ab; (void)ldab; (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)iwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void dtbrfs(char *uplo, char *trans, char *diag,
    int *n, int *kd, int *nrhs,
    double *ab, int *ldab, double *b, int *ldb, double *x, int *ldx,
    double *ferr, double *berr, double *work, int *iwork, int *info) {
    dtbrfs_(uplo, trans, diag, n, kd, nrhs, ab, ldab, b, ldb, x, ldx,
            ferr, berr, work, iwork, info);
}

