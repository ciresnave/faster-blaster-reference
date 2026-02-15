/**
 * @file dlasw.c
 * @brief DLASW - Swap rows (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlasw_(int *n, double *a, int *lda, int *k1, int *k2) {
  if (*n <= 0 || *k1 <= 0 || *k2 <= 0 || *k1 == *k2)
    return;

  int i1 = *k1 - 1;
  int i2 = *k2 - 1;

  for (int j = 0; j < *n; j++) {
    double temp = a[i1 + j * (*lda)];
    a[i1 + j * (*lda)] = a[i2 + j * (*lda)];
    a[i2 + j * (*lda)] = temp;
  }
}


