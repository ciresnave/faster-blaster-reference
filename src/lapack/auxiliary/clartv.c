#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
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

/* clartv: no-underscore C alias for Fortran-convention clartv_ */
FBR_EXPORT void clartv(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                        int *incc) {
    clartv_(n, x, incx, y, incy, c, s, incc);
}
