/* dlargv */
#include <blas_reference.h>

#include "../../../include/blas_attributes.h"

extern void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r);

LAPACK_KERNEL FBR_EXPORT void dlargv_(const int *n, double *x, const int *incx, double *y, const int *incy, double *c,
                                      const int *incc, double *s, const int *incs) {
    int ix = 0;
    int iy = 0;
    int ic = 0;
    int is = 0;

    if (n == NULL || incx == NULL || incy == NULL || incc == NULL || incs == NULL) {
        return;
    }

    if (*n <= 0 || x == NULL || y == NULL || c == NULL || s == NULL) {
        return;
    }

    for (int i = 0; i < *n; ++i) {
        double r = 0.0;
        dlartg_(&x[ix], &y[iy], &c[ic], &s[is], &r);
        x[ix] = r;
        ix += *incx;
        iy += *incy;
        ic += *incc;
        is += *incs;
    }
}
