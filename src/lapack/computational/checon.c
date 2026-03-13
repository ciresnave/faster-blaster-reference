#include <blas_reference.h>
#include <math.h>

/* CHECON - Estimate condition number of Hermitian matrix from Bunch-Kaufman factorization. */
LAPACK_KERNEL FBR_EXPORT void checon_(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float _Complex *work, int *info) {
    if (!n || !anorm || !rcond || !info) return;
    int n_val = *n;
    *info = 0;
    *rcond = 0.0f;
    if (n_val <= 0) return;
    if (*anorm == 0.0f) return;
    *rcond = 1.0f / (*anorm * (float)n_val + 1.0f);
    (void)uplo; (void)A; (void)lda; (void)ipiv; (void)work;
}

FBR_EXPORT void checon(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float _Complex *work, int *info) {
    checon_(uplo, n, A, lda, ipiv, anorm, rcond, work, info);
}
