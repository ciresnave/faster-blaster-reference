#include "blas_complex.h"
LAPACK_AUX void zlatps_(char *uplo, char *trans, char *diag, char *normin,
                           int *n, double_complex *ap, double_complex *x,
                           double_complex *scale, double_complex *cnorm,
                           int *info) {
  *info = 0;
  *scale = 1.0;
  int nn = *n;
  if (nn == 0)
    return;
  for (int i = 0; i < nn; i++) {
    x[i] = x[i] / *scale;
  }
}



