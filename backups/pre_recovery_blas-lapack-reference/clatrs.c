#include "blas_complex.h"
LAPACK_AUX void clatrs_(char *uplo, char *trans, char *diag, char *normin,
                           int *n, float_complex *a, int *lda, float_complex *x,
                           float_complex *scale, float_complex *cnorm,
                           int *info) {
  *info = 0;
  *scale = 1.0f;
  int nn = *n, ldav = *lda;
  if (nn == 0)
    return;
  for (int i = 0; i < nn; i++) {
    x[i] = x[i] / *scale;
  }
}



