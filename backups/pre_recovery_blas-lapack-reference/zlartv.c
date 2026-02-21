#include "blas_complex.h"
LAPACK_AUX void zlartv_(int *n, double_complex *x, int *incx,
                           double_complex *y, int *incy, double *c,
                           double_complex *s, int *incc) {
  int nn = *n, ix = 0, iy = 0, ic = 0;
  int incxv = *incx, incyv = *incy, inccv = *incc;
  for (int i = 0; i < nn; i++) {
    double_complex xi = x[ix];
    double_complex yi = y[iy];
    double_complex temp = c[ic] * xi + s[ic] * yi;
    y[iy] = c[ic] * yi - s[ic] * xi;
    x[ix] = temp;
    ix += incxv;
    iy += incyv;
    ic += inccv;
  }
}



