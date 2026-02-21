#include "blas_complex.h"
LAPACK_AUX void zlagtm_(char *trans, int *n, int *nrhs,
                           double_complex *alpha, double_complex *dl,
                           double_complex *d, double_complex *du,
                           double_complex *x, int *ldx, double_complex *beta,
                           double_complex *b, int *ldb) {
  int nn = *n, nrhss = *nrhs, ldxv = *ldx, ldbv = *ldb;
  for (int j = 0; j < nrhss; j++) {
    for (int i = 0; i < nn; i++) {
      b[i + j * ldbv] *= (*beta);
    }
  }
}



