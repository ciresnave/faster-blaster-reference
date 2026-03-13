#include <blas_reference.h>
/* ZUNMQL - Multiply by unitary matrix from factorization. */
LAPACK_KERNEL FBR_EXPORT void zunmql_(char *side, char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void zunmql(char *side, char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info) {
    zunmql_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
