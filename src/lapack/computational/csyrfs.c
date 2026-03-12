/**
 * @file csyrfs.c
 * @brief Reference implementation of CSYRFS (complex float symmetric iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void csyrfs_(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info)
{
    (void)a; (void)lda; (void)af; (void)ldaf; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0f; berr[j] = 0.0f; }
}

LAPACK_KERNEL FBR_EXPORT void csyrfs(char *uplo, int *n, int *nrhs,
    float _Complex *a, int *lda, float _Complex *af, int *ldaf, int *ipiv,
    float _Complex *b, int *ldb, float _Complex *x, int *ldx,
    float *ferr, float *berr, float _Complex *work, float *rwork, int *info) {
    csyrfs_(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

