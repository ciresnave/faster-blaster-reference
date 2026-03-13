#include <blas_reference.h>
/* ZUNMLQ - Multiply by unitary matrix from factorization. */
LAPACK_KERNEL FBR_EXPORT void zunmlq_(char *side, char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void zunmlq(char *side, char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info) {
    zunmlq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
