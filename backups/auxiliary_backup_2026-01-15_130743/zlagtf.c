#include "blas_complex.h"
LAPACK_AUX void zlagtf_(int *n, double_complex *a, double_complex *lambda,
                           double_complex *b, double_complex *c,
                           double_complex *tol, double_complex *d, int *in,
                           int *info) {
  *info = 0;
  int nn = *n;
  for (int k = 0; k < nn - 1; k++) {
    if (b[k] == 0.0) {
      *info = k + 1;
      return;
    }
    d[k] = c[k] / b[k];
    b[k + 1] -= a[k] * d[k];
  }
}



