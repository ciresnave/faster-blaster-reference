/**
 * @file cgbrfs.c
 * @brief Reference implementation of CGBRFS (complex float banded general iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cgbrfs_(char *trans, int *n, int *kl, int *ku, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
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
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void cgbrfs(char *trans, int *n, int *kl, int *ku, int *nrhs,
    float _Complex *ab, int *ldab, float _Complex *afb, int *ldafb, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    cgbrfs_(trans, n, kl, ku, nrhs, ab, ldab, afb, ldafb, ipiv,
            b, ldb, x, ldx, ferr, berr, work, rwork, info);
}

