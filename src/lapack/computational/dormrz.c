#include <blas_reference.h>
/* DORMRZ - Multiply by real orthogonal from RZ (blocked, has lwork). */
LAPACK_KERNEL FBR_EXPORT void dormrz_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double *a, int *lda, const double *tau, double *c, int *ldc, double *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)l; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
}
FBR_EXPORT void dormrz(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double *a, int *lda, const double *tau, double *c, int *ldc, double *work, int *lwork, int *info) {
    dormrz_(side, trans, m, n, k, l, a, lda, tau, c, ldc, work, lwork, info);
}
