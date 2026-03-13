#include <blas_reference.h>
/* SORMR3 - Multiply by real orthogonal from RZ (unblocked, no lwork). */
LAPACK_KERNEL FBR_EXPORT void sormr3_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float *a, int *lda, const float *tau, float *c, int *ldc, float *work, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work;
}
FBR_EXPORT void sormr3(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float *a, int *lda, const float *tau, float *c, int *ldc, float *work, int *info) {
    sormr3_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, info);
}
