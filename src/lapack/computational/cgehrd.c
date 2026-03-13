#include <blas_reference.h>

extern void cgehd2_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *info);

/* CGEHRD - Reduce to upper Hessenberg form (blocked, complex single).
   Reference implementation uses unblocked algorithm. */
LAPACK_KERNEL FBR_EXPORT void cgehrd_(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    if (!n || !ilo || !ihi || !lda || !info) return;
    *info = 0;
    if (*n <= 0) return;
    cgehd2_(n, ilo, ihi, A, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void cgehrd(int *n, int *ilo, int *ihi, float _Complex *A, int *lda,
    float _Complex *tau, float _Complex *work, int *lwork, int *info) {
    cgehrd_(n, ilo, ihi, A, lda, tau, work, lwork, info);
}
