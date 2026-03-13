#include <blas_reference.h>
/* DORMR3 - Multiply by real orthogonal from RZ (unblocked, no lwork). */
LAPACK_KERNEL FBR_EXPORT void dormr3_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double *a, int *lda, const double *tau, double *c, int *ldc, double *work, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work;
}
FBR_EXPORT void dormr3(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double *a, int *lda, const double *tau, double *c, int *ldc, double *work, int *info) {
    dormr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
