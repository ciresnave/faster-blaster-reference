#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void zlartg_(double _Complex *, double _Complex *, double *, double _Complex *, double _Complex *);

LAPACK_AUX FBR_EXPORT void zlargv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
                        double _Complex *s, int *incc) {
    int nn = *n, ix = 0, iy = 0, ic = 0;
    int incxv = *incx, incyv = *incy, inccv = *incc;

    for (int i = 0; i < nn; i++) {
        double _Complex r;
        zlartg_(&x[ix], &y[iy], &c[ic], &s[ic], &r);
        x[ix] = r;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}

/* zlargv: no-underscore C alias for Fortran-convention zlargv_ */
FBR_EXPORT void zlargv(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
                        double _Complex *s, int *incc) {
    zlargv_(n, x, incx, y, incy, c, s, incc);
}
