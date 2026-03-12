/* cgebrd - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cgebrd_(int *m, int *n, float _Complex *a, int *lda,
    float *d, float *e, float _Complex *tauq, float _Complex *taup,
    float _Complex *work, int *lwork, int *info)
{
    (void)m;
    (void)n;
    (void)a;
    (void)lda;
    (void)d;
    (void)e;
    (void)tauq;
    (void)taup;
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (*m == 0 || *n == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
