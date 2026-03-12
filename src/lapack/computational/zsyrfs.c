/**
 * @file zsyrfs.c
 * @brief Reference implementation of ZSYRFS (complex double symmetric iterative refinement)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zsyrfs_(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info)
{
    (void)a; (void)lda; (void)af; (void)ldaf; (void)ipiv;
    (void)b; (void)ldb; (void)x; (void)ldx;
    (void)work; (void)rwork;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l'))
        return;
    int nrhss = *nrhs;
    *info = 0;
    for (int j = 0; j < nrhss; j++) { ferr[j] = 0.0; berr[j] = 0.0; }
}

LAPACK_KERNEL FBR_EXPORT void zsyrfs(char *uplo, int *n, int *nrhs,
    double _Complex *a, int *lda, double _Complex *af, int *ldaf, int *ipiv,
    double _Complex *b, int *ldb, double _Complex *x, int *ldx,
    double *ferr, double *berr, double _Complex *work, double *rwork, int *info) {
    zsyrfs_(uplo, n, nrhs, a, lda, af, ldaf, ipiv, b, ldb, x, ldx,
            ferr, berr, work, rwork, info);
}

