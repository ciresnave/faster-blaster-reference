/**
 * @file slasor.c
 * @brief SLASOR - Sort eigenvalue/eigenvector matrix
 * Sorts eigenvalues and corresponding eigenvectors
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void slasor_(char *id, int *n, float *d, int *info) {
  *info = 0;
  if (*n <= 1)
    return;

  int inc = (*id == 'I' || *id == 'i'); // Increasing order

  // Bubble sort
  for (int i = 0; i < *n - 1; i++) {
    for (int j = 0; j < *n - i - 1; j++) {
      int swap = inc ? (d[j] > d[j + 1]) : (d[j] < d[j + 1]);
      if (swap) {
        float temp = d[j];
        d[j] = d[j + 1];
        d[j + 1] = temp;
      }
    }
  }
}


