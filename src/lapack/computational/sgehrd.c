/* sgehrd - Reduce to upper Hessenberg form (delegates to unblocked sgehd2_) */
#include <blas_reference.h>

extern void sgehd2_(int *n, int *ilo, int *ihi, float *a, int *lda, float *tau, float *work, int *info);

LAPACK_KERNEL FBR_EXPORT void sgehrd_(const int *n, const int *ilo, const int *ihi, float *A,
             const int *lda, float *tau, float *work, const int *lwork,
             int *info) {
    if (!n || !ilo || !ihi || !lda || !info)
        return;
    *info = 0;
    /* Workspace query */
    if (lwork && *lwork == -1) {
        work[0] = (float)(*n > 2 ? (*n * 64) : 1);
        return;
    }
    if (*n <= 0)
        return;
    int n_m = *n, ilo_m = *ilo, ihi_m = *ihi, lda_m = *lda;
    sgehd2_(&n_m, &ilo_m, &ihi_m, A, &lda_m, tau, work, info);
    (void)lwork;
}
