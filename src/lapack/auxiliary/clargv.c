#include <blas_reference.h>
#include "../../../include/complex_math_builtins.h"

extern void clartg_(float _Complex *, float _Complex *, float *, float _Complex *, float _Complex *);

LAPACK_AUX FBR_EXPORT void clargv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                        int *incc) {
    int nn = *n, ix = 0, iy = 0, ic = 0;
    int incxv = *incx, incyv = *incy, inccv = *incc;

    for (int i = 0; i < nn; i++) {
        float _Complex r;
        clartg_(&x[ix], &y[iy], &c[ic], &s[ic], &r);
        x[ix] = r;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}

/* clargv: no-underscore C alias for Fortran-convention clargv_ */
FBR_EXPORT void clargv(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c, float _Complex *s,
                        int *incc) {
    clargv_(n, x, incx, y, incy, c, s, incc);
}
