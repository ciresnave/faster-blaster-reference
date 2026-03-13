#include <blas_reference.h>
#include <math.h>

/* CPOCON - Condition number estimate for complex Hermitian positive definite matrix.
   Uses Cholesky factor from cpotrf. */
LAPACK_KERNEL FBR_EXPORT void cpocon_(char *uplo, int *n, float _Complex *A, int *lda,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    if (!n || !anorm || !rcond || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    *rcond = 0.0f;
    if (n_val <= 0) return;
    if (*anorm == 0.0f) return;
    /* Conservative estimate using diagonal of Cholesky factor */
    float min_diag = 1e30f;
    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
    for (int i = 0; i < n_val; i++) {
        float d = cabsf(A[i + i*lda_val]);
        if (d < min_diag) min_diag = d;
    }
    if (min_diag <= 0.0f) { *rcond = 0.0f; return; }
    *rcond = (min_diag * min_diag) / (*anorm * (float)n_val);
    if (*rcond > 1.0f) *rcond = 1.0f;
    (void)uplo; (void)A; (void)lda; (void)work; (void)rwork;
}

FBR_EXPORT void cpocon(char *uplo, int *n, float _Complex *A, int *lda,
    float *anorm, float *rcond, float _Complex *work, float *rwork, int *info) {
    cpocon_(uplo, n, A, lda, anorm, rcond, work, rwork, info);
}
