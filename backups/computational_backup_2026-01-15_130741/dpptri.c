/* DPPTRI: Invert packed positive definite matrix using Cholesky (double) */
#include <math.h>
#include <string.h>

extern void dtptri_(const char *uplo, const char *diag, const int *n,
                    double *ap, int *info);

LAPACK_KERNEL void dpptri_(const char *uplo, const int *n, double *ap, int *info) {
  int nn = *n;
  char uplo_val = *uplo;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  }

  if (nn == 0)
    return;

  char diag = 'N';
  dtptri_(&uplo_val, &diag, &nn, ap, info);
  if (*info != 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      double ajj = ap[jj];

      for (int i = 0; i <= j; i++) {
        int ji = (i < j) ? (j * (j + 1) / 2 + i) : (i * (i + 1) / 2 + j);
        double sum = 0.0;

        for (int k = j; k < nn; k++) {
          int ki = (i < k) ? (k * (k + 1) / 2 + i) : (i * (i + 1) / 2 + k);
          int kj = (j < k) ? (k * (k + 1) / 2 + j) : (j * (j + 1) / 2 + k);
          sum += ap[ki] * ap[kj];
        }
        ap[ji] = sum;
      }
      jj += j + 2;
    }
  } else {
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      for (int i = j; i < nn; i++) {
        double sum = 0.0;

        for (int k = 0; k <= j; k++) {
          int kj = jj - j + k;
          int ki = jj + (i - j) * (i + j + 1) / 2 - j + k;
          sum += ap[kj] * ap[ki];
        }
        ap[jj + i - j] = sum;
      }
      jj += nn - j;
    }
  }
}

