#include "blas_complex.h"
LAPACK_AUX void clagtm_(char *trans, int *n, int *nrhs, float_complex *alpha,
                           float_complex *dl, float_complex *d,
                           float_complex *du, float_complex *x, int *ldx,
                           float_complex *beta, float_complex *b, int *ldb) {
  int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;
  for (int j = 0; j < nrhss; j++) {
    for (int i = 0; i < nn; i++) {
      b[i + j * ldbv] *= (*beta);
    }
  }
}



