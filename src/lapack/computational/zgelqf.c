#include <blas_reference.h>

/* ZGELQF - Blocked LQ factorization (complex double precision).
   Calls zgelq2_ for the actual computation. */
extern void zgelq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void zgelqf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    zgelq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgelqf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgelqf_(m, n, A, lda, tau, work, lwork, info);
}
