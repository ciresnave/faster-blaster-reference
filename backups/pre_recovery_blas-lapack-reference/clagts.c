#include "blas_complex.h"
LAPACK_AUX void clagts_(int *job, int *n, float_complex *a, float_complex *b,
                           float_complex *c, float_complex *d, int *in,
                           float_complex *y, float_complex *tol, int *info) {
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



