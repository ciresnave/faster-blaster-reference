/* dgehrd - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dgehrd_(int *n, int *ilo, int *ihi, double *a, int *lda,
    double *tau, double *work, int *lwork, int *info)
{
    (void)n;
    (void)ilo;
    (void)ihi;
    (void)a;
    (void)lda;
    (void)tau;
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (*n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
