/* zunmqr - corrected Fortran-style stub wrapper
 * Previously had wrong cgeev-style signature, causing crashes.
 * Replaced with correct signature matching Fortran ABI convention.
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zunmqr_(const char *side, const char *trans, int *m, int *n, int *k,
    const double _Complex *a, int *lda, const double _Complex *tau,
    double _Complex *c, int *ldc, double _Complex *work, int *lwork, int *info)
{
    (void)side;
    (void)trans;
    (void)m;
    (void)n;
    (void)k;
    (void)a;
    (void)lda;
    (void)tau;
    (void)c;
    (void)ldc;
    (void)work;
    (void)lwork;
    if (info) *info = 0;
    if (*m == 0 || *n == 0 || *k == 0) return;
    /* Stub: no-op with correct signature for n=0 safety */
}
