#include "blas_complex.h"
LAPACK_AUX void clahrd_(int *n, int *k, int *nb, float_complex *a, int *lda,
                           float_complex *tau, float_complex *t, int *ldt,
                           float_complex *y, int *ldy) {
  int nn = *n, kk = *k, nbb = *nb, ldav = *lda, ldtv = *ldt, ldyv = *ldy;
  if (nn <= 0 || nbb <= 0)
    return;
  for (int i = 0; i < nbb; i++) {
    tau[i] = 0.0f;
  }
}



