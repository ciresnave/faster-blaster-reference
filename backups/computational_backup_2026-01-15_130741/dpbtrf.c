/* DPBTRF: Cholesky factorization of banded positive definite matrix (double) */
#include <math.h>
#include <string.h>

#define MAX(a, b) (((a) > (b)) ? (a) : (b))
#define MIN(a, b) (((a) < (b)) ? (a) : (b))

LAPACK_KERNEL void dpbtrf_(const char *uplo, const int *n, const int *kd, double *ab,
             const int *ldab, int *info) {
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
    for (int j = 0; j < nn; j++) {
      int kn = MIN(kdd, nn - j - 1);

      for (int k = 0; k < kn; k++) {
        double sum = 0.0;
        int l_start = MAX(0, kdd - k);
        for (int l = l_start; l < kdd; l++) {
          sum += ab[l + j * ldabb] * ab[l - kdd + k + (j + k + 1) * ldabb];
        }
        ab[kdd - k - 1 + (j + k + 1) * ldabb] -= sum;
      }

      double sum = 0.0;
      for (int l = 1; l <= kdd && l <= j; l++) {
        double val = ab[kdd - l + j * ldabb];
        sum += val * val;
      }
      ab[kdd + j * ldabb] -= sum;

      if (ab[kdd + j * ldabb] <= 0.0) {
        *info = j + 1;
        return;
      }

      double ajj = sqrt(ab[kdd + j * ldabb]);
      ab[kdd + j * ldabb] = ajj;

      if (kn > 0) {
        for (int k = 0; k < kn; k++) {
          ab[kdd - k - 1 + (j + k + 1) * ldabb] /= ajj;
        }
      }
    }
  } else {
    for (int j = 0; j < nn; j++) {
      int kn = MIN(kdd, nn - j - 1);

      double sum = 0.0;
      for (int k = MAX(0, j - kdd); k < j; k++) {
        double val = ab[j - k + k * ldabb];
        sum += val * val;
      }
      ab[0 + j * ldabb] -= sum;

      if (ab[0 + j * ldabb] <= 0.0) {
        *info = j + 1;
        return;
      }

      double ajj = sqrt(ab[0 + j * ldabb]);
      ab[0 + j * ldabb] = ajj;

      for (int i = 1; i <= kn; i++) {
        double sum2 = 0.0;
        for (int k = MAX(0, j - kdd); k < j; k++) {
          sum2 += ab[j - k + k * ldabb] * ab[j + i - k + k * ldabb];
        }
        ab[i + j * ldabb] = (ab[i + j * ldabb] - sum2) / ajj;
      }
    }
  }
}

