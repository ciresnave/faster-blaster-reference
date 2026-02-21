#include "blas_complex.h"
LAPACK_AUX void clatbs_(char *uplo, char *trans, char *diag, char *normin,
                           int *n, int *kd, float_complex *ab, int *ldab,
                           float_complex *x, float_complex *scale,
                           float_complex *cnorm, int *info) {
  *info = 0;
  *scale = 1.0f;
  int nn = *n;
  if (nn == 0)
    return;
}



