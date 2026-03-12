#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlartv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
                        double _Complex *s, int *incc) {
    int nn = *n, ix = 0, iy = 0, ic = 0;
    int incxv = *incx, incyv = *incy, inccv = *incc;

    for (int i = 0; i < nn; i++) {
        double _Complex xi = x[ix];
        double _Complex yi = y[iy];
        double _Complex temp = c[ic] * xi + s[ic] * yi;
        y[iy] = c[ic] * yi - s[ic] * xi;
        x[ix] = temp;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}

/* zlartv: no-underscore C alias for Fortran-convention zlartv_ */
FBR_EXPORT void zlartv(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
                        double _Complex *s, int *incc) {
    zlartv_(n, x, incx, y, incy, c, s, incc);
}
