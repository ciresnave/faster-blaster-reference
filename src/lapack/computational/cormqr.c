/* CORMQR - compatibility alias to CUNMQR. */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cormqr_(char *side, char *trans, int *m, int *n, int *k, float _Complex *a, int *lda,
                                      float _Complex *tau, float _Complex *c, int *ldc, float _Complex *work,
                                      int *lwork, int *info) {
    cunmqr_(side, trans, m, n, k, a, lda, tau, c, ldc, work, lwork, info);
}
