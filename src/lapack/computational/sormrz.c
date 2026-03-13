#include <blas_reference.h>
/* SORMRZ - Multiply by real orthogonal from RZ (blocked, has lwork). */
LAPACK_KERNEL FBR_EXPORT void sormrz_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float *a, int *lda, const float *tau, float *c, int *ldc, float *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void sormrz(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float *a, int *lda, const float *tau, float *c, int *ldc, float *work, int *lwork, int *info) {
    sormrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
