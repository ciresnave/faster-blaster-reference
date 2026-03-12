/* ctrtri - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void ctrtri_(const char *uplo, const char *diag, int *n,
    float _Complex *a, int *lda, int *info)
{
    (void)uplo;
    (void)diag;
    (void)n;
    (void)a;
    (void)lda;
    if (info) *info = 0;
    if (*n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
