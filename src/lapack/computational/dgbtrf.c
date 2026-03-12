/* dgbtrf - LU factorization with partial pivoting for banded matrices (double
 * precision) */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void dgbtrf_(const int *m, const int *n, const int *kl, const int *ku,
             double *AB, const int *ldab, int *ipiv, int *info) {
  int mm = *m, nn = *n, kl_val = *kl, ku_val = *ku, ldab_val = *ldab;
  int i, j, jp, ju, l;
  double diag, tmp;

  *info = 0;

  /* Error checking */
  if (mm < 0) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (kl_val < 0) {
    *info = -3;
    return;
  }
  if (ku_val < 0) {
    *info = -4;
    return;
  }
  if (ldab_val < (2 * kl_val + ku_val + 1)) {
    *info = -6;
    return;
  }

  if (mm == 0 || nn == 0)
    return;

  int minmn = (mm < nn) ? mm : nn;

  /* Band LU factorization */
  for (j = 0; j < nn && j < mm; j++) {
      int j_start = (j - ku_val >= 0) ? (j - ku_val) : 0;
      int i_end = ((j + kl_val) < mm) ? (j + kl_val) : (mm - 1);

      /* Find maximum element in column j (partial pivoting) */
      int pivot_row = j;
      double max_val = fabs(AB[(kl_val + ku_val) + j * ldab_val]);
      for (i = j + 1; i <= i_end; i++) {
          int brow = kl_val + ku_val + i - j;
          double val = fabs(AB[brow + j * ldab_val]);
          if (val > max_val) {
              max_val = val;
              pivot_row = i;
          }
      }

      ipiv[j] = pivot_row + 1;

      if (max_val == 0.0) {
          *info = j + 1;
          return;
      }

      /* Swap rows j and pivot_row across the band */
      if (pivot_row != j) {
          int kl_up = (j + kl_val < nn) ? (j + kl_val) : (nn - 1);
          for (l = j_start; l <= kl_up; l++) {
              int bj = kl_val + ku_val + j - l;
              int bpv = kl_val + ku_val + pivot_row - l;
              if (bj >= 0 && bpv >= 0 && l < nn) {
                  tmp = AB[bj + l * ldab_val];
                  AB[bj + l * ldab_val] = AB[bpv + l * ldab_val];
                  AB[bpv + l * ldab_val] = tmp;
              }
          }
      }

      /* Diagonal pivot */
      diag = AB[(kl_val + ku_val) + j * ldab_val];

      /* Compute multipliers (store in lower band) */
      for (i = j + 1; i <= i_end; i++) {
          int brow = kl_val + ku_val + i - j;
          AB[brow + j * ldab_val] /= diag;
      }

      /* Update trailing submatrix */
      ju = ((j + ku_val + 1) < nn) ? (j + ku_val + 1) : nn;
      for (l = j + 1; l < ju; l++) {
          int bjl = kl_val + ku_val + j - l;
          if (bjl >= 0) {
              double pivot_col = AB[bjl + l * ldab_val];
              for (i = j + 1; i <= i_end; i++) {
                  int bmult = kl_val + ku_val + i - j;
                  int bil = kl_val + ku_val + i - l;
                  if (bil >= 0) {
                      AB[bil + l * ldab_val] -= AB[bmult + j * ldab_val] * pivot_col;
                  }
              }
          }
      }
  }
}
