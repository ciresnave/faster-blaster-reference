/* ztrtrs - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ztrtrs_(const char *uplo, const char *trans, const char *diag,
    int *n, int *nrhs, const double _Complex *a, int *lda,
    double _Complex *b, int *ldb, int *info)
{
    (void)uplo;
    (void)trans;
    (void)diag;
    (void)n;
    (void)nrhs;
    (void)a;
    (void)lda;
    (void)b;
    (void)ldb;
    if (info) *info = 0;
    if (*n == 0 || *nrhs == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
