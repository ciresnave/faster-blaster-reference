/* cgivnm - complex Givens rotation with stable norm computation. */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"

extern void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn, float _Complex *r);

LAPACK_KERNEL FBR_EXPORT void cgivnm_(float _Complex *a, float _Complex *b, float *c, float _Complex *s,
                                      float _Complex *r) {
    if (!a || !b || !c || !s || !r) {
        return;
    }

    clartg_(a, b, c, s, r);
}
