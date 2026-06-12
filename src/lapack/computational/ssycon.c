#include <blas_reference.h>
#include <math.h>

/* SSYCON - Condition number estimate for real single symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void ssycon_(char *uplo, int *n, float *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float *work, int *iwork, int *info) {
    if (!uplo || !n || !lda || !anorm || !rcond || !info)
        return;
    int n_val = *n;
    *info = 0;
    *rcond = 0.0f;
    if (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (*lda < (n_val > 0 ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (*anorm < 0.0f) {
        *info = -6;
        return;
    }
    if (n_val == 0) {
        *rcond = 1.0f;
        return;
    }
    if (*anorm == 0.0f) return;
    (void)work;
    (void)iwork;
    /* Estimate ainvnorm as max(1/|D[k,k]|) from the LDL^T factorization */
    float ainvnorm = 0.0f;
    for (int k = 0; k < n_val; k++) {
        float diag = fabsf(A[k + (long)k * (*lda)]);
        if (diag <= 0.0f)
            return; /* singular */
        float inv_d = 1.0f / diag;
        if (inv_d > ainvnorm)
            ainvnorm = inv_d;
    }
    *rcond = 1.0f / ((*anorm) * ainvnorm);
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    (void)ipiv;
}

