/* SPPTRF: Cholesky factorization of packed positive definite matrix (single) */
#include <math.h>
#include <string.h>

LAPACK_KERNEL void spptrf_(const char *uplo, const int *n, float *ap, int *info) {
  /* SPPTRF: Cholesky factorization A = U^T*U or A = L*L^T for packed storage
   * ap: packed storage (column-major for upper, row-major for lower)
   */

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
    // Upper triangular: A = U^T * U
    // Packed storage: column j starts at index j*(j+1)/2
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      // Update diagonal element
      float ajj = ap[jj];
      for (int k = 0; k < j; k++) {
        int kj = k * (k + 1) / 2 + k + (j - k);
        if (j - k <= k) {
          kj = j * (j + 1) / 2 + k;
        }
        ajj -= ap[kj] * ap[kj];
      }

      if (ajj <= 0.0f) {
        *info = j + 1;
        return;
      }

      ajj = sqrtf(ajj);
      ap[jj] = ajj;

      // Update off-diagonal elements in column j
      for (int i = j + 1; i < nn; i++) {
        int ji = j * (j + 1) / 2 + j + (i - j);
        if (i - j > j) {
          ji = i * (i + 1) / 2 + j;
        }

        float sum = 0.0f;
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
    // Lower triangular: A = L * L^T
    int jj = 0;
    for (int j = 0; j < nn; j++) {
      // Update diagonal
      float ajj = ap[jj];
      for (int k = 0; k < j; k++) {
        float ljk = ap[jj - j + k];
        ajj -= ljk * ljk;
      }

      if (ajj <= 0.0f) {
        *info = j + 1;
        return;
      }

      ajj = sqrtf(ajj);
      ap[jj] = ajj;

      // Update column below diagonal
      for (int i = j + 1; i < nn; i++) {
        float sum = 0.0f;
        for (int k = 0; k < j; k++) {
          sum += ap[jj - j + k] * ap[jj + (i - j) * (i + j + 1) / 2 + k];
        }
        ap[jj + i - j] = (ap[jj + i - j] - sum) / ajj;
      }
      jj += nn - j;
    }
  }
}

