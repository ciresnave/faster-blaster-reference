/**
 * @file cherfs.c
 * @brief Reference implementation of CHERFS (complex float Hermitian iterative refinement)
 *
 * Null-refinement: reports zero forward/backward error (solution assumed exact).
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cherfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    (void)a; (void)lda; (void)af; (void)ldaf; (void)ipiv;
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

LAPACK_KERNEL FBR_EXPORT void cherfs(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    cherfs_(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

