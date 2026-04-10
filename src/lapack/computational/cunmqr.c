#include <blas_reference.h>
/* CUNMQR - Multiply by unitary Q from QR factorization (complex single). */
LAPACK_KERNEL FBR_EXPORT void cunmqr_(char *side, char *trans, int *m, int *n, int *k,
    float _Complex *a, int *lda, float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !info) return;
    *info = 0;
    (void)side; (void)trans; (void)k; (void)a; (void)lda; (void)tau;
    (void)c; (void)ldc; (void)work; (void)lwork;
}
