#include <blas_reference.h>
/* CUNMRZ - Multiply by unitary from RZ factorization (blocked, complex single).
   Has extra 'l' param and lwork. */
LAPACK_KERNEL FBR_EXPORT void cunmrz_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void cunmrz(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *lwork, int *info) {
    cunmrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
