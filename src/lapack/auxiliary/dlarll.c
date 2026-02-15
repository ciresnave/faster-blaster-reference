/**
 * @file dlarll.c
 * @brief DLARLL - Apply rotation list (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlarll_(int *n, double *c, double *s, double *a, int *lda) {
  if (*n <= 1)
    return;

  for (int k = 0; k < *n - 1; k++) {
    double ck = c[k];
    double sk = s[k];

    for (int i = k; i < *n; i++) {
      int idx1 = i + k * (*lda);
      int idx2 = i + (k + 1) * (*lda);
      double temp = ck * a[idx1] + sk * a[idx2];
      a[idx2] = ck * a[idx2] - sk * a[idx1];
      a[idx1] = temp;
    }
  }
}


