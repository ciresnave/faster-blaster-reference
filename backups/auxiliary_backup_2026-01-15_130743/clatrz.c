#include "blas_complex.h"
LAPACK_AUX void clatrz_(int *m, int *n, int *l, float_complex *a, int *lda,
                           float_complex *tau, float_complex *work) {
  int mm = *m, nn = *n, ll = *l, ldav = *lda;
  if (ll == 0)
    return;
  for (int i = 0; i < mm; i++) {
    tau[i] = 0.0f;
  }
}



