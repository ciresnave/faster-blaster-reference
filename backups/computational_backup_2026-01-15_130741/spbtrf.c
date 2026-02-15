/* SPBTRF: Cholesky factorization of banded positive definite matrix (single) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))

LAPACK_KERNEL void spbtrf_(const char *uplo, const int *n, const int *kd, float *ab,
             const int *ldab, int *info) {
  /* SPBTRF: Cholesky factorization A = U^T*U or A = L*L^T for banded matrix
   * ab: banded storage with kd super/subdiagonals
   */

  int nn = *n;
  int kdd = *kd;
  int ldabb = *ldab;
  char uplo_val = *uplo;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  } else if (kdd < 0) {
    *info = -3;
    return;
  } else if (ldabb < kdd + 1) {
    *info = -5;
    return;
  }

  if (nn == 0)
    return;

  if (uplo_val == 'U' || uplo_val == 'u') {
    // Upper banded: A = U^T * U
    for (int j = 0; j < nn; j++) {
      // Update diagonal and off-diagonal elements
      int kn = MIN(kdd, nn - j - 1);

      // Update A(j,j) and A(j,j+1:j+kn)
      for (int k = 0; k < kn; k++) {
        float sum = 0.0f;
        int l_start = MAX(0, kdd - k);
        for (int l = l_start; l < kdd; l++) {
          sum += ab[l + j * ldabb] * ab[l - kdd + k + (j + k + 1) * ldabb];
        }
        ab[kdd - k - 1 + (j + k + 1) * ldabb] -= sum;
      }

      // Update diagonal
      float sum = 0.0f;
      for (int l = 1; l <= kdd && l <= j; l++) {
        float val = ab[kdd - l + j * ldabb];
        sum += val * val;
      }
      ab[kdd + j * ldabb] -= sum;

      if (ab[kdd + j * ldabb] <= 0.0f) {
        *info = j + 1;
        return;
      }

      float ajj = sqrtf(ab[kdd + j * ldabb]);
      ab[kdd + j * ldabb] = ajj;

      // Scale off-diagonal
      if (kn > 0) {
        for (int k = 0; k < kn; k++) {
          ab[kdd - k - 1 + (j + k + 1) * ldabb] /= ajj;
        }
      }
    }
  } else {
    // Lower banded: A = L * L^T
    for (int j = 0; j < nn; j++) {
      int kn = MIN(kdd, nn - j - 1);

      // Update diagonal
      float sum = 0.0f;
      for (int k = MAX(0, j - kdd); k < j; k++) {
        float val = ab[j - k + k * ldabb];
        sum += val * val;
      }
      ab[0 + j * ldabb] -= sum;

      if (ab[0 + j * ldabb] <= 0.0f) {
        *info = j + 1;
        return;
      }

      float ajj = sqrtf(ab[0 + j * ldabb]);
      ab[0 + j * ldabb] = ajj;

      // Update and scale column below diagonal
      for (int i = 1; i <= kn; i++) {
        float sum2 = 0.0f;
        for (int k = MAX(0, j - kdd); k < j; k++) {
          sum2 += ab[j - k + k * ldabb] * ab[j + i - k + k * ldabb];
        }
        ab[i + j * ldabb] = (ab[i + j * ldabb] - sum2) / ajj;
      }
    }
  }
}

