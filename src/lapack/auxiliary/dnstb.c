/**
 * @file dnstb.c
 * @brief DNSTB - Tridiagonal norm (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dnstb_(int *n, int *kd, double *ab, int *ldab,
                          double *norm) {
  if (*n <= 0) {
    *norm = 0.0;
    return;
  }

  int nn = *n;
  int k = *kd;
  *norm = 0.0;

  for (int j = 0; j < nn; j++) {
    double sum = 0.0;
    int i_start = (j > k) ? (j - k) : 0;
    int i_end = (j + k < nn) ? (j + k) : (nn - 1);

    for (int i = i_start; i <= i_end; i++) {
      int band_idx = k + i - j + j * (*ldab);
      sum += fabs(ab[band_idx]);
    }

    if (sum > *norm)
      *norm = sum;
  }
}


