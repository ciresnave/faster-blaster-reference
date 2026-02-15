#include <math.h>

extern void dlartg_(double *, double *, double *, double *, double *);

LAPACK_AUX void dlargv_(int *n, double *x, int *incx, double *y, int *incy,
                           double *c, double *s, int *incc) {
  int nn = *n, ix = 0, iy = 0, ic = 0;
  int incxv = *incx, incyv = *incy, inccv = *incc;

  for (int i = 0; i < nn; i++) {
    double r;
    dlartg_(&x[ix], &y[iy], &c[ic], &s[ic], &r);
    x[ix] = r;
    ix += incxv;
    iy += incyv;
    ic += inccv;
  }
}


