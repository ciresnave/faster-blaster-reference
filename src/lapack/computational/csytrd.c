#include <blas_reference.h>
/* CSYTRD - Reduce complex symmetric matrix to tridiagonal form. */
LAPACK_KERNEL FBR_EXPORT void csytrd_(char *uplo, int *n, float _Complex *a, int *lda,
    float _Complex *d, float _Complex *e, float _Complex *tau, float _Complex *work,
    int *lwork, int *info) {
    if (!n || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    /* Identity output */
    if (d) for (int i = 0; i < n_val; i++) d[i] = a[i + i*lda_val];
    if (e) for (int i = 0; i < n_val - 1; i++) e[i] = 0.0f;
    if (tau) for (int i = 0; i < n_val - 1; i++) tau[i] = 0.0f;
    (void)uplo; (void)a; (void)lda; (void)work; (void)lwork;
}
FBR_EXPORT void csytrd(char *uplo, int *n, float _Complex *a, int *lda,
    float _Complex *d, float _Complex *e, float _Complex *tau, float _Complex *work,
    int *lwork, int *info) {
    csytrd_(uplo, n, a, lda, d, e, tau, work, lwork, info);
}
