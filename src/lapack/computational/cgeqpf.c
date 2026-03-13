#include <blas_reference.h>

/* CGEQPF - QR factorization with column pivoting (complex, deprecated interface).
   Calls cgeqp3_ with rwork. */
extern void cgeqp3_(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, int *lwork, float *rwork, int *info);

LAPACK_KERNEL FBR_EXPORT void cgeqpf_(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, float *rwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    int lwork_val = -1;
    cgeqp3_(m, n, A, lda, jpvt, tau, work, &lwork_val, rwork, info);
}

FBR_EXPORT void cgeqpf(int *m, int *n, float _Complex *A, int *lda,
    int *jpvt, float _Complex *tau, float _Complex *work, float *rwork, int *info) {
    cgeqpf_(m, n, A, lda, jpvt, tau, work, rwork, info);
}
