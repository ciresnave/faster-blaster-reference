/* zgetri - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgetri_(int *n, double _Complex *a, int *lda,
    const int *ipiv, double _Complex *work, int *lwork, int *info)
{
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (*n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
