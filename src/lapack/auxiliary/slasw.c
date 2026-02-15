/**
 * @file slasw.c
 * @brief SLASW - Swap rows or columns of matrix
 * Swaps rows i1 and i2 of matrix A
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slasw_(int *n, float *a, int *lda, int *k1, int *k2) {
  if (*n <= 0 || *k1 <= 0 || *k2 <= 0 || *k1 == *k2)
    return;

  int i1 = *k1 - 1; // Convert to 0-based
  int i2 = *k2 - 1;

  // Swap rows i1 and i2
  for (int j = 0; j < *n; j++) {
    float temp = a[i1 + j * (*lda)];
    a[i1 + j * (*lda)] = a[i2 + j * (*lda)];
    a[i2 + j * (*lda)] = temp;
  }
}


