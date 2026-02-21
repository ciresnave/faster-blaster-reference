#include "blas_complex.h"
LAPACK_AUX void zlapmt_(int *forwrd, int *m, int *n, double_complex *x,
                           int *ldx, int *k) {
  int mm = *m, nn = *n, ldxv = *ldx;
  if (*forwrd) {
    for (int j = 0; j < nn; j++) {
      int kk = k[j] - 1;
      if (kk != j) {
        for (int i = 0; i < mm; i++) {
          double_complex temp = x[i + j * ldxv];
          x[i + j * ldxv] = x[i + kk * ldxv];
          x[i + kk * ldxv] = temp;
        }
      }
    }
  }
}



