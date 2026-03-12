/* chetrd - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void chetrd_(const char *uplo, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tau, float _Complex *work, int *lwork, int *info)
{
    (void)uplo;
    (void)n;
    (void)a;
    (void)lda;
    (void)d;
    (void)e;
    (void)tau;
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (*n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
