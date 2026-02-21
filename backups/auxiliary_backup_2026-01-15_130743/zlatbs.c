#include "blas_complex.h"
LAPACK_AUX void zlatbs_(char *uplo, char *trans, char *diag, char *normin,
                           int *n, int *kd, double_complex *ab, int *ldab,
                           double_complex *x, double_complex *scale,
                           double_complex *cnorm, int *info) {
  *info = 0;
  *scale = 1.0;
  int nn = *n;
  if (nn == 0)
    return;
}



