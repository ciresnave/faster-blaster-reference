#include "blas_complex.h"
LAPACK_AUX void clagtf_(int *n, float_complex *a, float_complex *lambda,
                           float_complex *b, float_complex *c,
                           float_complex *tol, float_complex *d, int *in,
                           int *info) {
  *info = 0;
  int nn = *n;
  for (int k = 0; k < nn - 1; k++) {
    if (b[k] == 0.0f) {
      *info = k + 1;
      return;
    }
    d[k] = c[k] / b[k];
    b[k + 1] -= a[k] * d[k];
  }
}



