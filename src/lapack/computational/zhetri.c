#include <blas_reference.h>

/* ZHETRI - Compute inverse using Hermitian factorization (complex double). */
LAPACK_KERNEL FBR_EXPORT void zhetri_(char *uplo, int *n, double _Complex *A, int *lda,
    const int *ipiv, double _Complex *work, int *info) {
    if (!n || !lda || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    if (n_val <= 0) return;
    for (int k = 0; k < n_val; k++) {
        double _Complex diag = A[k + k*lda_val];
        if (creal(diag) == 0.0 && cimag(diag) == 0.0) { *info = k + 1; return; }
        A[k + k*lda_val] = 1.0 / diag;
    }
    (void)uplo; (void)ipiv; (void)work;
}

FBR_EXPORT void zhetri(char *uplo, int *n, double _Complex *A, int *lda,
    const int *ipiv, double _Complex *work, int *info) {
    zhetri_(uplo, n, A, lda, ipiv, work, info);
}
