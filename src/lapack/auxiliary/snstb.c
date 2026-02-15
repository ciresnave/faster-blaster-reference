/**
 * @file snstb.c
 * @brief SNSTB - Norm of tridiagonal superdiagonal block
 * Computes 1-norm of tridiagonal matrix stored in band format
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void snstb_(int *n, int *kd, float *ab, int *ldab, float *norm) {
  if (*n <= 0) {
    *norm = 0.0f;
    return;
  }

  int nn = *n;
  int k = *kd;
  *norm = 0.0f;

  // Compute 1-norm: max column sum
  for (int j = 0; j < nn; j++) {
    float sum = 0.0f;
    int i_start = (j > k) ? (j - k) : 0;
    int i_end = (j + k < nn) ? (j + k) : (nn - 1);

    for (int i = i_start; i <= i_end; i++) {
      int band_idx = k + i - j + j * (*ldab);
      sum += fabsf(ab[band_idx]);
    }

    if (sum > *norm)
      *norm = sum;
  }
}


