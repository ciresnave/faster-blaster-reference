#include <blas_reference.h>

extern void zgehd2_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *info);

/* ZGEHRD - Reduce to upper Hessenberg form (blocked, complex double).
   Reference implementation uses unblocked algorithm. */
LAPACK_KERNEL FBR_EXPORT void zgehrd_(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    *info = 0;
    if (*n <= 0) return;
    zgehd2_(n, ilo, ihi, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void zgehrd(int *n, int *ilo, int *ihi, double _Complex *A, int *lda,
    double _Complex *tau, double _Complex *work, int *lwork, int *info) {
    zgehrd_(n, ilo, ihi, A, lda, tau, work, lwork, info);
}
