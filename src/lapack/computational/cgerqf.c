#include <blas_reference.h>

extern void cgerq2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

/* CGERQF - RQ factorization (complex single precision, blocked wrapper). */
LAPACK_KERNEL FBR_EXPORT void cgerqf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    cgerq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgerqf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgerqf_(m, n, A, lda, tau, work, lwork, info);
}
