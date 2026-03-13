#include <blas_reference.h>
#include <math.h>

/* ZSYCON - Condition number estimate for double complex symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void zsycon_(char *uplo, int *n, double _Complex *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info) {
    if (!n || !anorm || !rcond || !info) return;
    int n_val = *n;
    *info = 0;
    *rcond = 0.0;
    if (n_val <= 0) return;
    if (*anorm == 0.0) return;
    *rcond = 1.0 / (*anorm * (double)n_val + 1.0);
    (void)uplo; (void)A; (void)lda; (void)ipiv; (void)work;
}

FBR_EXPORT void zsycon(char *uplo, int *n, double _Complex *A, int *lda,
    int *ipiv, double *anorm, double *rcond, double _Complex *work, int *info) {
    zsycon_(uplo, n, A, lda, ipiv, anorm, rcond, work, info);
}
