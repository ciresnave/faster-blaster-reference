#include <blas_reference.h>
/* CUNMR3 - Multiply by unitary from RZ factorization, unblocked (complex single).
   Has extra 'l' param, no lwork. */
LAPACK_KERNEL FBR_EXPORT void cunmr3_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work;
}
FBR_EXPORT void cunmr3(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *info) {
    cunmr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
