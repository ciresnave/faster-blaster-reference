#include "blas_complex.h"
LAPACK_AUX void zlatrd_(char *uplo, int *n, int *nb, double_complex *a,
                           int *lda, double_complex *e, double_complex *tau,
                           double_complex *w, int *ldw) {
  int nn = *n, nbb = *nb;
  if (nn <= 0 || nbb <= 0)
    return;
  for (int i = 0; i < nbb; i++) {
    tau[i] = 0.0;
    if (i < nn - 1) {
      e[i] = 0.0;
    }
  }
}



