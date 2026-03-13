#include <blas_reference.h>

extern void zgeqp3_(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, int *lwork, double *rwork, int *info);

LAPACK_KERNEL FBR_EXPORT void zgeqpf_(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, double *rwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    int lwork_val = -1;
    zgeqp3_(m, n, A, lda, jpvt, tau, work, &lwork_val, rwork, info);
}

FBR_EXPORT void zgeqpf(int *m, int *n, double _Complex *A, int *lda,
    int *jpvt, double _Complex *tau, double _Complex *work, double *rwork, int *info) {
    zgeqpf_(m, n, A, lda, jpvt, tau, work, rwork, info);
}
