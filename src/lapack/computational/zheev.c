/* zheev - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zheev_(const char *jobz, const char *uplo, int *n,
    double _Complex *a, int *lda, double *w,
    double _Complex *work, int *lwork, double *rwork, int *info)
{
    (void)jobz;
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)w;
    (void)work;
    (void)lwork;
    (void)rwork;
    if (info) *info = 0;
    if (*n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
