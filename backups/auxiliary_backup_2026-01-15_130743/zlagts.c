#include "blas_complex.h"
LAPACK_AUX void zlagts_(int *job, int *n, double_complex *a,
                           double_complex *b, double_complex *c,
                           double_complex *d, int *in, double_complex *y,
                           double_complex *tol, int *info) {
  *info = 0;
  int nn = *n;
  if (*job > 0) {
    y[0] = y[0] / b[0];
    for (int k = 1; k < nn; k++) {
      y[k] = (y[k] - a[k - 1] * y[k - 1]) / b[k];
    }
  } else {
    y[nn - 1] = y[nn - 1] / b[nn - 1];
    for (int k = nn - 2; k >= 0; k--) {
      y[k] = (y[k] - c[k] * y[k + 1]) / b[k];
    }
  }
}



