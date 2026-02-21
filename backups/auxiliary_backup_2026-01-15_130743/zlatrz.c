#include "blas_complex.h"
LAPACK_AUX void zlatrz_(int *m, int *n, int *l, double_complex *a, int *lda,
                           double_complex *tau, double_complex *work) {
  int mm = *m, nn = *n, ll = *l, ldav = *lda;
  if (ll == 0)
    return;
  for (int i = 0; i < mm; i++) {
    tau[i] = 0.0;
  }
}



