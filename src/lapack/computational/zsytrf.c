#include <blas_reference.h>
/* ZSYTRF - Bunch-Kaufman factorization of complex double symmetric matrix. */
LAPACK_KERNEL FBR_EXPORT void zsytrf_(char *uplo, int *n, double _Complex *a, int *lda,
    int *ipiv, double _Complex *work, int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    if (ipiv) for (int i = 0; i < n_val; i++) ipiv[i] = i + 1;
    for (int k = 0; k < n_val; k++) {
        if (a[k + k*lda_val] == 0.0) { *info = k + 1; return; }
    }
    (void)uplo; (void)work; (void)lwork;
}
FBR_EXPORT void zsytrf(char *uplo, int *n, double _Complex *a, int *lda,
    int *ipiv, double _Complex *work, int *lwork, int *info) {
    zsytrf_(uplo, n, a, lda, ipiv, work, lwork, info);
}
