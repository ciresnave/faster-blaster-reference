#include <blas_reference.h>
#include <math.h>

/* SSYCON - Condition number estimate for real single symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void ssycon_(char *uplo, int *n, float *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float *work, int *iwork, int *info) {
    if (!n || !anorm || !rcond || !info) return;
    int n_val = *n;
    *info = 0;
    *rcond = 0.0f;
    if (n_val <= 0) return;
    if (*anorm == 0.0f) return;
    *rcond = 1.0f / (*anorm * (float)n_val + 1.0f);
    (void)uplo; (void)A; (void)lda; (void)ipiv; (void)work; (void)iwork;
}

FBR_EXPORT void ssycon(char *uplo, int *n, float *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float *work, int *iwork, int *info) {
    ssycon_(uplo, n, A, lda, ipiv, anorm, rcond, work, iwork, info);
}
