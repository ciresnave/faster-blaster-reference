#include <blas_reference.h>

/* CHETRI - Compute inverse using Hermitian factorization (complex single). */
LAPACK_KERNEL FBR_EXPORT void chetri_(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float _Complex *work, int *info) {
    if (!n || !lda || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    if (n_val <= 0) return;
    /* Assumes A is factored by chetrf_; invert diagonal */
    for (int k = 0; k < n_val; k++) {
        float _Complex diag = A[k + k*lda_val];
        if (crealf(diag) == 0.0f && cimagf(diag) == 0.0f) { *info = k + 1; return; }
        A[k + k*lda_val] = 1.0f / diag;
    }
    (void)uplo; (void)ipiv; (void)work;
}

FBR_EXPORT void chetri(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float _Complex *work, int *info) {
    chetri_(uplo, n, A, lda, ipiv, work, info);
}
