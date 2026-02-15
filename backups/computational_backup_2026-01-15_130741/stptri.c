/* STPTRI: Invert packed triangular matrix (single) */
#include <math.h>
#include <string.h>

LAPACK_KERNEL void stptri_(const char *uplo, const char *diag, const int *n, float *ap,
             int *info) {
  /* STPTRI: Compute inverse of packed triangular matrix
   * Uses blocked algorithm with packed storage format
   */

  int nn = *n;
  char uplo_val = *uplo;
  char diag_val = *diag;
  int unit_diag = (diag_val == 'U' || diag_val == 'u');

  *info = 0;

  if (nn < 0) {
    *info = -3;
    return;
  }

  if (nn == 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    // Upper triangular: invert diagonal then columns
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      if (!unit_diag) {
        ap[jj] = 1.0f / ap[jj];
        if (ap[jj] == 0.0f) {
          *info = j + 1;
          return;
        }
      }

      // Compute elements j-1 down to 0 of column j
      for (int i = j - 1; i >= 0; i--) {
        int ji = j * (j + 1) / 2 + i;
        float sum = 0.0f;

        for (int k = i + 1; k <= j; k++) {
          int ki = k * (k + 1) / 2 + i;
          int jk = (k < j) ? (j * (j + 1) / 2 + k) : (k * (k + 1) / 2 + j);
          sum += ap[ki] * ap[jk];
        }

        float ajj = unit_diag ? 1.0f : ap[jj];
        ap[ji] = -sum * ajj;
      }
      jj += j + 2;
    }
  } else {
    // Lower triangular
    int jj = nn * (nn + 1) / 2 - 1;
    for (int j = nn - 1; j >= 0; j--) {
      jj -= nn - j;

      if (!unit_diag) {
        if (ap[jj] == 0.0f) {
          *info = j + 1;
          return;
        }
        ap[jj] = 1.0f / ap[jj];
      }

      for (int i = nn - 1; i > j; i--) {
        float sum = 0.0f;
        int jj_i = jj + i - j;

        for (int k = j + 1; k <= i; k++) {
          int kk = jj + (k - j) * (2 * nn - k - j + 1) / 2;
          int ik = kk + i - k;
          int jk = jj + k - j;
          sum += ap[ik] * ap[jk];
        }

        float ajj = unit_diag ? 1.0f : ap[jj];
        ap[jj_i] = -sum * ajj;
      }
    }
  }
}

