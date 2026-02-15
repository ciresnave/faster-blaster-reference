/**
 * @file dlarto.c
 * @brief DLARTO - Orthogonal transformation (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlarto_(int *dir, int *m, int *n, double *a, int *lda,
                           double *c, double *s) {
  if (*m <= 0 || *n <= 0)
    return;

  double cc = *c;
  double ss = *s;

  if (*dir == 0) {
    for (int j = 0; j < *n; j++) {
      for (int i = 0; i < *m - 1; i++) {
        int idx1 = i + j * (*lda);
        int idx2 = (i + 1) + j * (*lda);
        double temp = cc * a[idx1] + ss * a[idx2];
        a[idx2] = cc * a[idx2] - ss * a[idx1];
        a[idx1] = temp;
      }
    }
  } else {
    for (int i = 0; i < *m; i++) {
      for (int j = 0; j < *n - 1; j++) {
        int idx1 = i + j * (*lda);
        int idx2 = i + (j + 1) * (*lda);
        double temp = cc * a[idx1] + ss * a[idx2];
        a[idx2] = cc * a[idx2] - ss * a[idx1];
        a[idx1] = temp;
      }
    }
  }
}


