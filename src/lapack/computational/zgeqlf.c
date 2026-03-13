#include <blas_reference.h>

extern void zgeql2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void zgeqlf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    zgeql2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgeqlf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgeqlf_(m, n, A, lda, tau, work, lwork, info);
}
