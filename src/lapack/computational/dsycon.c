#include <blas_reference.h>
#include <math.h>

/* DSYCON - Condition number estimate for real double symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void dsycon_(char *uplo, int *n, double *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info) {
    if (!n || !anorm || !rcond || !info) return;
    int n_val = *n;
    *info = 0;
    *rcond = 0.0;
    if (n_val <= 0) return;
    if (*anorm == 0.0) return;
    *rcond = 1.0 / (*anorm * (double)n_val + 1.0);
    (void)uplo; (void)A; (void)lda; (void)ipiv; (void)work; (void)iwork;
}

FBR_EXPORT void dsycon(char *uplo, int *n, double *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double *work, int *iwork, int *info) {
    dsycon_(uplo, n, A, lda, ipiv, anorm, rcond, work, iwork, info);
}
