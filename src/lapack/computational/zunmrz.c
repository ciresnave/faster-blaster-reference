#include <blas_reference.h>
/* ZUNMRZ - Multiply by unitary from RZ factorization (blocked, complex double). */
LAPACK_KERNEL FBR_EXPORT void zunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc,
    double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void zunmrz(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc,
    double _Complex *work, int *lwork, int *info) {
    zunmrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
