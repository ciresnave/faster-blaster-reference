#include "blas_complex.h"
LAPACK_AUX void clartv_(int *n, float_complex *x, int *incx,
                           float_complex *y, int *incy, float *c,
                           float_complex *s, int *incc) {
  int nn = *n, ix = 0, iy = 0, ic = 0;
  int incxv = *incx, incyv = *incy, inccv = *incc;
  for (int i = 0; i < nn; i++) {
    float_complex xi = x[ix];
    float_complex yi = y[iy];
    float_complex temp = c[ic] * xi + s[ic] * yi;
    y[iy] = c[ic] * yi - s[ic] * xi;
    x[ix] = temp;
    ix += incxv;
    iy += incyv;
    ic += inccv;
  }
}



