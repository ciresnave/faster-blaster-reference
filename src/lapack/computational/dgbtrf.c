/* dgbtrf - LU factorization with partial pivoting for banded matrices (double
 * precision) */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void dgbtrf_(const int *m, const int *n, const int *kl, const int *ku,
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
    /* Determine pivot column range */
    int j_start = (j - ku_val >= 0) ? (j - ku_val) : 0;

    /* Determine pivot row range for column j */
    int i_start = j;
    int i_end = ((j + kl_val) < mm) ? (j + kl_val) : (mm - 1);

    /* Find maximum element (partial pivoting) */
    int pivot_row = j;
    double max_val = fabs(AB[kl_val + ku_val + j - j + j * ldab_val]);

    for (i = j + 1; i <= i_end; i++) {
      int band_row = kl_val + ku_val + j - i;
      if (band_row >= 0) {
        double val = fabs(AB[band_row + j * ldab_val]);
        if (val > max_val) {
          max_val = val;
          pivot_row = i;
        }
      }
    }

    ipiv[j] = pivot_row + 1; /* 1-based index */

    /* Check for singularity */
    if (max_val == 0.0) {
      *info = j + 1;
      return;
    }

    /* Swap rows if needed */
    if (pivot_row != j) {
      int kl_up = (j + kl_val >= nn) ? (nn - 1) : (j + kl_val);
      for (l = j_start; l <= kl_up; l++) {
        int band_j = kl_val + ku_val + j - l;
        int band_piv = kl_val + ku_val + pivot_row - l;
        if (band_j >= 0 && band_piv >= 0 && l < nn) {
          tmp = AB[band_j + l * ldab_val];
          AB[band_j + l * ldab_val] = AB[band_piv + l * ldab_val];
          AB[band_piv + l * ldab_val] = tmp;
        }
      }
    }

    /* Compute LU factorization of submatrix */
    diag = AB[kl_val + ku_val + j - j + j * ldab_val];

    /* Scale column j below diagonal */
    for (i = j + 1; i <= i_end; i++) {
      int band_row = kl_val + ku_val + j - i;
      if (band_row >= 0) {
        AB[band_row + j * ldab_val] /= diag;
      }
    }

    /* Update trailing submatrix */
    ju = ((j + ku_val + 1) < nn) ? (j + ku_val + 1) : nn;

    for (l = j + 1; l < ju; l++) {
      int band_jl = kl_val + ku_val + j - l;
      if (band_jl >= 0) {
        tmp = AB[band_jl + l * ldab_val];

        for (i = j + 1; i <= i_end; i++) {
          int band_row = kl_val + ku_val + j - i;
          int band_il = kl_val + ku_val + i - l;
          if (band_row >= 0 && band_il >= 0) {
            AB[band_il + l * ldab_val] -= AB[band_row + j * ldab_val] * tmp;
          }
        }

        AB[band_jl + l * ldab_val] = tmp;
      }
    }
  }
}

