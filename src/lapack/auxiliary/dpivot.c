/**
 * @file dpivot.c
 * @brief DPIVOT - Pivot reordering (double)
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dpivot_(int *n, double *a, int *lda, int *ipiv) {
  if (*n <= 0 || *lda < *n)
    return;

  for (int i = 0; i < *n; i++) {
    int k = ipiv[i] - 1;
    if (k != i) {
      for (int j = 0; j < *n; j++) {
        double temp = a[i + j * (*lda)];
        a[i + j * (*lda)] = a[k + j * (*lda)];
        a[k + j * (*lda)] = temp;
      }
    }
  }
}



