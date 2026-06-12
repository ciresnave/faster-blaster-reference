#include <blas_reference.h>
#include <math.h>

/* CSYCON - Condition number estimate for complex symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void csycon_(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float *anorm, float *rcond, float _Complex *work, int *info) {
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
    float ainvnorm = 0.0f;
    for (int k = 0; k < n_val; k++) {
        float diag = cabsf(A[k + (long)k * (*lda)]);
        if (diag <= 0.0f)
            return;
        float inv_d = 1.0f / diag;
        if (inv_d > ainvnorm)
            ainvnorm = inv_d;
    }
    *rcond = 1.0f / ((*anorm) * ainvnorm);
    if (*rcond > 1.0f)
        *rcond = 1.0f;
    (void)ipiv;
}

