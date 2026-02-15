#include <math.h>

extern void slartg_(float *, float *, float *, float *, float *);

LAPACK_AUX void slargv_(int *n, float *x, int *incx, float *y, int *incy,
                           float *c, float *s, int *incc) {
  int nn = *n, ix = 0, iy = 0, ic = 0;
  int incxv = *incx, incyv = *incy, inccv = *incc;

  for (int i = 0; i < nn; i++) {
    float r;
    slartg_(&x[ix], &y[iy], &c[ic], &s[ic], &r);
    x[ix] = r;
    ix += incxv;
    iy += incyv;
    ic += inccv;
  }
}


