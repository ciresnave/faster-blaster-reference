#include "blas_complex.h"
LAPACK_AUX void clatrd_(char *uplo, int *n, int *nb, float_complex *a,
                           int *lda, float_complex *e, float_complex *tau,
                           float_complex *w, int *ldw) {
  int nn = *n, nbb = *nb;
  if (nn <= 0 || nbb <= 0)
    return;
  for (int i = 0; i < nbb; i++) {
    tau[i] = 0.0f;
    if (i < nn - 1) {
      e[i] = 0.0f;
    }
  }
}



