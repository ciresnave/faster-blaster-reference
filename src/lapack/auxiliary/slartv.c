#include <blas_reference.h>

/*
 * SLARTV applies a vector of real plane rotations to pairs of real vectors.
 *
 * For i = 0, 1, ..., n-1:
 *   x(i) = c(i) * x(i) + s(i) * y(i)
 *   y(i) = c(i) * y(i) - s(i) * x(i)
 *
 * where c and s are real scalars stored in vectors with stride incc.
 */
LAPACK_AUX FBR_EXPORT void slartv_(int *n, float *x, int *incx, float *y,
                                   int *incy, float *c, float *s, int *incc) {
    int nn = *n, incxv = *incx, incyv = *incy, inccv = *incc;
    int ix = 0, iy = 0, ic = 0;

    for (int i = 0; i < nn; i++) {
        float xi = x[ix];
        float yi = y[iy];
        x[ix] = c[ic] * xi + s[ic] * yi;
        y[iy] = c[ic] * yi - s[ic] * xi;
        ix += incxv;
        iy += incyv;
        ic += inccv;
    }
}
