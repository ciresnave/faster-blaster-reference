#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

/*
 * CLARTV applies a vector of complex plane rotations to pairs of complex
 * single-precision vectors.
 *
 * For i = 0, 1, ..., n-1:
 *   x(i) = c(i) * x(i) + s(i) * y(i)
 *   y(i) = c(i) * y(i) - conjf(s(i)) * x(i)
 *
 * where c is real and s is complex, stored in vectors with stride incc.
 */
LAPACK_AUX FBR_EXPORT void clartv_(int *n, float _Complex *x, int *incx, float _Complex *y, int *incy, float *c,
                                   float _Complex *s, int *incc) {
    int nn = *n, incxv = *incx, incyv = *incy, inccv = *incc;
    int ix = 0, iy = 0, ic = 0;

    for (int i = 0; i < nn; i++) {
        float _Complex xi = x[ix];
        float _Complex yi = y[iy];
        /* conjf(s[ic]) for the y update per LAPACK spec */
        float _Complex sc;
        __real__ sc = __real__ s[ic];
        __imag__ sc = -__imag__ s[ic];
        x[ix] = c[ic] * xi + s[ic] * yi;
        y[iy] = c[ic] * yi - sc * xi;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}
