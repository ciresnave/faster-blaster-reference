/**
 * @file spivot.c
 * @brief SPIVOT - Apply pivot reordering to matrix rows
 * Reorders rows of A according to pivot vector IPIV
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void spivot_(int *n, float *a, int *lda, int *ipiv) {
  if (*n <= 0 || *lda < *n)
    return;

  // Apply row interchanges from ipiv
  for (int i = 0; i < *n; i++) {
    int k = ipiv[i] - 1; // Convert to 0-based
    if (k != i) {
      // Swap rows i and k
      for (int j = 0; j < *n; j++) {
        float temp = a[i + j * (*lda)];
        a[i + j * (*lda)] = a[k + j * (*lda)];
        a[k + j * (*lda)] = temp;
      }
    }
  }
}


