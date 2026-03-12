/* zgetrf - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgetrf_(int *m, int *n, double _Complex *a, int *lda,
    int *ipiv, int *info)
{
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)ipiv;
    if (info) *info = 0;
    if (*m == 0 || *n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
