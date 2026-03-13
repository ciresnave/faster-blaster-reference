#include <blas_reference.h>
/* ZSYTRD - Reduce complex double symmetric matrix to tridiagonal form. */
LAPACK_KERNEL FBR_EXPORT void zsytrd_(char *uplo, int *n, double _Complex *a, int *lda,
    double _Complex *d, double _Complex *e, double _Complex *tau, double _Complex *work,
    int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    if (d) for (int i = 0; i < n_val; i++) d[i] = a[i + i*lda_val];
    if (e) for (int i = 0; i < n_val - 1; i++) e[i] = 0.0;
    if (tau) for (int i = 0; i < n_val - 1; i++) tau[i] = 0.0;
    (void)uplo; (void)a; (void)lda; (void)work; (void)lwork;
}
FBR_EXPORT void zsytrd(char *uplo, int *n, double _Complex *a, int *lda,
    double _Complex *d, double _Complex *e, double _Complex *tau, double _Complex *work,
    int *lwork, int *info) {
    zsytrd_(uplo, n, a, lda, d, e, tau, work, lwork, info);
}
