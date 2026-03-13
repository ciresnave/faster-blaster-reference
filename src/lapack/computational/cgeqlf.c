#include <blas_reference.h>

extern void cgeql2_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

LAPACK_KERNEL FBR_EXPORT void cgeqlf_(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    cgeql2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgeqlf(int *m, int *n, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgeqlf_(m, n, A, lda, tau, work, lwork, info);
}
