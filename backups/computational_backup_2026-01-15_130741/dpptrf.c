/* DPPTRF: Cholesky factorization of packed positive definite matrix (double) */
#include <math.h>
#include <string.h>

LAPACK_KERNEL void dpptrf_(const char *uplo, const int *n, double *ap, int *info) {
  int nn = *n;
  char uplo_val = *uplo;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  }

  if (nn == 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      double ajj = ap[jj];
      for (int k = 0; k < j; k++) {
        int kj = (k < j) ? (j * (j + 1) / 2 + k) : (k * (k + 1) / 2 + j);
        ajj -= ap[kj] * ap[kj];
      }

      if (ajj <= 0.0) {
        *info = j + 1;
        return;
      }

      ajj = sqrt(ajj);
      ap[jj] = ajj;

      for (int i = j + 1; i < nn; i++) {
        int ji = (j < i) ? (i * (i + 1) / 2 + j) : (j * (j + 1) / 2 + i);

        double sum = 0.0;
        for (int k = 0; k < j; k++) {
          int kj = (k < j) ? (j * (j + 1) / 2 + k) : (k * (k + 1) / 2 + j);
          int ki = (k < i) ? (i * (i + 1) / 2 + k) : (k * (k + 1) / 2 + i);
          sum += ap[kj] * ap[ki];
        }
        ap[ji] = (ap[ji] - sum) / ajj;
      }
      jj += j + 2;
    }
  } else {
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      double ajj = ap[jj];
      for (int k = 0; k < j; k++) {
        double ljk = ap[jj - j + k];
        ajj -= ljk * ljk;
      }

      if (ajj <= 0.0) {
        *info = j + 1;
        return;
      }

      ajj = sqrt(ajj);
      ap[jj] = ajj;

      for (int i = j + 1; i < nn; i++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++) {
          sum += ap[jj - j + k] * ap[jj + (i - j) * (i + j + 1) / 2 + k];
        }
        ap[jj + i - j] = (ap[jj + i - j] - sum) / ajj;
      }
      jj += nn - j;
    }
  }
}

