#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlartv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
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
