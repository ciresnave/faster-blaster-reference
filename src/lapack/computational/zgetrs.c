/* zgetrs - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zgetrs_(const char *trans, int *n, int *nrhs,
    const double _Complex *a, int *lda, const int *ipiv,
    double _Complex *b, int *ldb, int *info)
{
    (void)trans;
    (void)n;
    (void)nrhs;
    (void)a;
    (void)lda;
    (void)ipiv;
    (void)b;
    (void)ldb;
    if (info) *info = 0;
    if (*n == 0 || *nrhs == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
