/* sgbtrf - LU factorization with partial pivoting for banded matrices (single
 * precision) */
#include <blas_reference.h>
#include <stdlib.h>
#include <string.h>

static void sgbtrf_unpack_to_dense(int m, int n, int kl, int ku, const float *ab, int ldab, float *dense) {
    for (int col = 0; col < n; ++col) {
        int row_start = (col > ku) ? (col - ku) : 0;
        int row_end = ((col + kl) < m) ? (col + kl) : (m - 1);

        for (int row = row_start; row <= row_end; ++row) {
            int band_row = kl + ku + row - col;
            dense[row + (col * m)] = ab[band_row + (col * ldab)];
        }
    }
}

static void sgbtrf_pack_from_dense(int m, int n, int kl, int ku, const float *dense, float *ab, int ldab) {
    size_t total = (size_t)ldab * (size_t)n;

    memset(ab, 0, total * sizeof(*ab));

    for (int col = 0; col < n; ++col) {
        int row_start = (col > (ku + kl)) ? (col - ku - kl) : 0;
        int row_end = ((col + kl) < m) ? (col + kl) : (m - 1);

        for (int row = row_start; row <= row_end; ++row) {
            int band_row = kl + ku + row - col;

            if (band_row >= 0 && band_row < ldab) {
                ab[band_row + (col * ldab)] = dense[row + (col * m)];
            }
        }
    }
}

LAPACK_KERNEL FBR_EXPORT void sgbtrf_(const int *m, const int *n, const int *kl, const int *ku,
             float *AB, const int *ldab, int *ipiv, int *info) {
  int mm = *m, nn = *n, kl_val = *kl, ku_val = *ku, ldab_val = *ldab;
  int minmn = (mm < nn) ? mm : nn;
  float *dense = NULL;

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
      if (mm > 0 && nn > 0) {
          *info = -6;
          return;
      }
  }

  if (mm == 0 || nn == 0)
    return;

  dense = (float *)calloc((size_t)mm * (size_t)nn, sizeof(*dense));
  if (dense == NULL) {
      return;
  }

  sgbtrf_unpack_to_dense(mm, nn, kl_val, ku_val, AB, ldab_val, dense);

  for (int col = 0; col < minmn; ++col) {
      int pivot_row = col;
      int row_end = ((col + kl_val) < mm) ? (col + kl_val) : (mm - 1);
      float max_value = fabsf(dense[col + (col * mm)]);

      for (int row = col + 1; row <= row_end; ++row) {
          float value = fabsf(dense[row + (col * mm)]);

          if (value > max_value) {
              max_value = value;
              pivot_row = row;
          }
      }

      ipiv[col] = pivot_row + 1;

      if (max_value == 0.0F) {
          if (*info == 0) {
              *info = col + 1;
          }
          continue;
      }

      if (pivot_row != col) {
          for (int rhs_col = 0; rhs_col < nn; ++rhs_col) {
              float tmp = dense[col + (rhs_col * mm)];
              dense[col + (rhs_col * mm)] = dense[pivot_row + (rhs_col * mm)];
              dense[pivot_row + (rhs_col * mm)] = tmp;
          }
      }

      for (int row = col + 1; row <= row_end; ++row) {
          dense[row + (col * mm)] /= dense[col + (col * mm)];
      }

      for (int rhs_col = col + 1; rhs_col < nn; ++rhs_col) {
          float upper_value = dense[col + (rhs_col * mm)];

          if (upper_value == 0.0F) {
              continue;
          }

          for (int row = col + 1; row <= row_end; ++row) {
              dense[row + (rhs_col * mm)] -= dense[row + (col * mm)] * upper_value;
          }
      }
  }

  sgbtrf_pack_from_dense(mm, nn, kl_val, ku_val, dense, AB, ldab_val);
  free(dense);
}
