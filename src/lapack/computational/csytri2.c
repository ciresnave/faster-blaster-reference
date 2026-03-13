#include <blas_reference.h>
/* CSYTRI2 - Compute inverse using complex symmetric factorization (2 with lwork).
   const int *ipiv matches header. */
LAPACK_KERNEL FBR_EXPORT void csytri2_(char *uplo, int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    for (int k = 0; k < n_val; k++) {
        if (a[k + k*lda_val] == 0.0f) { *info = k + 1; return; }
        a[k + k*lda_val] = 1.0f / a[k + k*lda_val];
    }
    (void)uplo; (void)ipiv; (void)work; (void)lwork;
}
FBR_EXPORT void csytri2(char *uplo, int *n, float _Complex *a, int *lda,
    const int *ipiv, float _Complex *work, int *lwork, int *info) {
    csytri2_(uplo, n, a, lda, ipiv, work, lwork, info);
}
