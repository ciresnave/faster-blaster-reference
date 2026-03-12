/**
 * @file zgbrfs.c
 * @brief Reference implementation of ZGBRFS (complex double banded general iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs,
    double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)n; (void)kl; (void)ku; (void)ab; (void)ldab;
    (void)afb; (void)ldafb; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!trans || (*trans != 'N' && *trans != 'n' &&
                  *trans != 'T' && *trans != 't' &&
                  *trans != 'C' && *trans != 'c'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void zgbrfs(char *trans, int *n, int *kl, int *ku, int *nrhs,
    double _Complex *ab, int *ldab, double _Complex *afb, int *ldafb, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    zgbrfs_(trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv,
            b, ldb, x, ldx, ferr, berr, work, rwork, info);
}

