/**
 * @file slarto.c
 * @brief SLARTO - Apply orthogonal transformation to matrix
 * Apply Givens rotation to rows or columns
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slarto_(int *dir, int *m, int *n, float *a, int *lda,
                           float *c, float *s) {
  if (*m <= 0 || *n <= 0)
    return;

  float cc = *c;
  float ss = *s;

  if (*dir == 0) { // Apply to rows
    for (int j = 0; j < *n; j++) {
      for (int i = 0; i < *m - 1; i++) {
        int idx1 = i + j * (*lda);
        int idx2 = (i + 1) + j * (*lda);
        float temp = cc * a[idx1] + ss * a[idx2];
        a[idx2] = cc * a[idx2] - ss * a[idx1];
        a[idx1] = temp;
      }
    }
  } else { // Apply to columns
    for (int i = 0; i < *m; i++) {
      for (int j = 0; j < *n - 1; j++) {
        int idx1 = i + j * (*lda);
        int idx2 = i + (j + 1) * (*lda);
        float temp = cc * a[idx1] + ss * a[idx2];
        a[idx2] = cc * a[idx2] - ss * a[idx1];
        a[idx1] = temp;
      }
    }
  }
}


