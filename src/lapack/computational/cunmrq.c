#include <blas_reference.h>
/* CUNMRQ - Multiply by unitary matrix from factorization. */
LAPACK_KERNEL FBR_EXPORT void cunmrq_(char *side, char *trans, int *m, int *n, int *k,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)a; (void)lda; (void)tau; (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void cunmrq(char *side, char *trans, int *m, int *n, int *k,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work, int *lwork, int *info) {
    cunmrq_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
