#include "blas_complex.h"
LAPACK_AUX void zlahrd_(int *n, int *k, int *nb, double_complex *a, int *lda,
                           double_complex *tau, double_complex *t, int *ldt,
                           double_complex *y, int *ldy) {
  int nn = *n, kk = *k, nbb = *nb, ldav = *lda, ldtv = *ldt, ldyv = *ldy;
  if (nn <= 0 || nbb <= 0)
    return;
  for (int i = 0; i < nbb; i++) {
    tau[i] = 0.0;
  }
}



