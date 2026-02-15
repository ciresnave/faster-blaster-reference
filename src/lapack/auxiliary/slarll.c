/**
 * @file slarll.c
 * @brief SLARLL - Apply list of rotations to lower triangular matrix
 * Applies sequence of Givens rotations
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slarll_(int *n, float *c, float *s, float *a, int *lda) {
  if (*n <= 1)
    return;

  // Apply n-1 rotations to make matrix lower triangular
  for (int k = 0; k < *n - 1; k++) {
    float ck = c[k];
    float sk = s[k];

    for (int i = k; i < *n; i++) {
      int idx1 = i + k * (*lda);
      int idx2 = i + (k + 1) * (*lda);
      float temp = ck * a[idx1] + sk * a[idx2];
      a[idx2] = ck * a[idx2] - sk * a[idx1];
      a[idx1] = temp;
    }
  }
}


