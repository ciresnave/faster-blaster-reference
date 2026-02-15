/**
 * @file slarlj.c
 * @brief SLARLJ - Apply random Jacobi rotation to matrix
 * Applies Jacobi rotation to selected columns
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slarlj_(int *n, float *a, int *lda, int *k1, int *k2,
                           float *c, float *s) {
  if (*n <= 0 || *k1 <= 0 || *k2 <= 0)
    return;

  int col1 = *k1 - 1; // Convert to 0-based
  int col2 = *k2 - 1;
  float cc = *c;
  float ss = *s;

  // Apply Jacobi rotation to columns k1 and k2
  for (int i = 0; i < *n; i++) {
    int idx1 = i + col1 * (*lda);
    int idx2 = i + col2 * (*lda);
    float temp = cc * a[idx1] + ss * a[idx2];
    a[idx2] = cc * a[idx2] - ss * a[idx1];
    a[idx1] = temp;
  }
}


