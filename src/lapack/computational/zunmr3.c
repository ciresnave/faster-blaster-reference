#include "rz_apply_internal.h"
#include <blas_reference.h>

/* ZUNMR3 - Multiply by unitary from RZ factorization, unblocked (complex double).
   Has extra 'l' param, no lwork. */
LAPACK_KERNEL FBR_EXPORT void zunmr3_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const double _Complex *a, int *lda, const double _Complex *tau, double _Complex *c, int *ldc,
    double _Complex *work, int *info) {
    if (!m || !n || !k || !l || !lda || !ldc || !info) {
        return;
    }
    (void)work;
    fb_zunmr3_impl(side, trans, *m, *n, *k, *l, a, *lda, tau, c, *ldc, info);
}
