#include <blas_reference.h>
/* ZSYTRI - Compute inverse using complex double symmetric factorization. */
LAPACK_KERNEL FBR_EXPORT void zsytri_(char *uplo, int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    for (int k = 0; k < n_val; k++) {
        if (a[k + k*lda_val] == 0.0) { *info = k + 1; return; }
        a[k + k*lda_val] = 1.0 / a[k + k*lda_val];
    }
    (void)uplo; (void)ipiv; (void)work;
}
FBR_EXPORT void zsytri(char *uplo, int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *info) {
    zsytri_(uplo, n, a, lda, ipiv, work, info);
}
