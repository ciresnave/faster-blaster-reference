#include <blas_reference.h>

extern void zgerq2_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

/* ZGERQF - RQ factorization (complex double precision, blocked wrapper). */
LAPACK_KERNEL FBR_EXPORT void zgerqf_(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!m || !n || !lda || !info) return;
    *info = 0;
    if (*m <= 0 || *n <= 0) return;
    zgerq2_(m, n, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgerqf(int *m, int *n, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgerqf_(m, n, A, lda, tau, work, lwork, info);
}
