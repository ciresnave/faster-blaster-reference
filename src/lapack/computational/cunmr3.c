#include "rz_apply_internal.h"
#include <blas_reference.h>

/* CUNMR3 - Multiply by unitary from RZ factorization, unblocked (complex single).
   Has extra 'l' param, no lwork. */
LAPACK_KERNEL FBR_EXPORT void cunmr3_(char *side, char *trans, int *m, int *n, int *k, int *l,
    const float _Complex *a, int *lda, const float _Complex *tau, float _Complex *c, int *ldc,
    float _Complex *work, int *info) {
    if (!m || !n || !k || !l || !lda || !ldc || !info) {
        return;
    }
    (void)work;
    fb_cunmr3_impl(side, trans, *m, *n, *k, *l, a, *lda, tau, c, *ldc, info);
}
