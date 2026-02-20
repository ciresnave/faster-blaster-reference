#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                        int *incc) {
    int nn = *n, ix = 0, iy = 0, ic = 0;
    int incxv = *incx, incyv = *incy, inccv = *incc;

    for (int i = 0; i < nn; i++) {
        float _Complex xi = x[ix];
        float _Complex yi = y[iy];
        float _Complex temp = c[ic] * xi + s[ic] * yi;
        y[iy] = c[ic] * yi - s[ic] * xi;
        x[ix] = temp;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}
