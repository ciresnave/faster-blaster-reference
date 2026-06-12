/* zgivnm - complex Givens rotation with stable norm computation. */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"

extern void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn,
                    double _Complex *r);

LAPACK_KERNEL FBR_EXPORT void zgivnm_(double _Complex *a, double _Complex *b, double *c, double _Complex *s,
                                      double _Complex *r) {
    if (!a || !b || !c || !s || !r) {
        return;
    }

    zlartg_(a, b, c, s, r);
}
