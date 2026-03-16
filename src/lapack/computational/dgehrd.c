/* dgehrd - Reduce to upper Hessenberg form (delegates to unblocked dgehd2_) */
#include <blas_reference.h>

extern void dgehd2_(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *info);

LAPACK_KERNEL FBR_EXPORT void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda,
    double *tau, double *work, int *lwork, int *info)
{
    if (!n || !ilo || !ihi || !lda || !info)
        return;
    *info = 0;
    if (*n <= 0)
        return;
    dgehd2_(n, ilo, ihi, a, lda, tau, work, info);
    (void)lwork;
}

FBR_EXPORT void dgehrd(int *n, int *ilo, int *ihi, double *a, int *lda, double *tau, double *work, int *lwork,
                       int *info) {
    dgehrd_(n, ilo, ihi, a, lda, tau, work, lwork, info);
}
