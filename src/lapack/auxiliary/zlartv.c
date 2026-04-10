#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

/*
 * ZLARTV applies a vector of complex plane rotations to pairs of complex
 * double-precision vectors.
 *
 * For i = 0, 1, ..., n-1:
 *   x(i) = c(i) * x(i) + s(i) * y(i)
 *   y(i) = c(i) * y(i) - conj(s(i)) * x(i)
 *
 * where c is real and s is complex, stored in vectors with stride incc.
 */
LAPACK_AUX FBR_EXPORT void zlartv_(int *n, double _Complex *x, int *incx, double _Complex *y, int *incy, double *c,
                                   double _Complex *s, int *incc) {
    int nn = *n, incxv = *incx, incyv = *incy, inccv = *incc;
    int ix = 0, iy = 0, ic = 0;

    for (int i = 0; i < nn; i++) {
        double _Complex xi = x[ix];
        double _Complex yi = y[iy];
        /* conj(s[ic]) for the y update per LAPACK spec */
        double _Complex sc;
        __real__ sc = __real__ s[ic];
        __imag__ sc = -__imag__ s[ic];
        x[ix] = c[ic] * xi + s[ic] * yi;
        y[iy] = c[ic] * yi - sc * xi;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}
