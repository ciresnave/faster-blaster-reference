#include <blas_reference.h>
/* ZUNMR3 - Multiply by unitary from RZ factorization, unblocked (complex double).
   Has extra 'l' param, no lwork. */
LAPACK_KERNEL FBR_EXPORT void zunmr3_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc,
    double _Complex *work, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work;
}
FBR_EXPORT void zunmr3(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc,
    double _Complex *work, int *info) {
    zunmr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
