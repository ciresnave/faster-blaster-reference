#include <blas_reference.h>

/* CGELQF - Blocked LQ factorization (complex single precision).
   Calls cgelq2_ for the actual computation. */
extern void cgelq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void cgelqf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    /* For reference implementation, use unblocked algorithm */
    cgelq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgelqf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgelqf_(m, n, A, lda, tau, work, lwork, info);
}
