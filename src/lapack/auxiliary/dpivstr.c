/**
 * @file dpivstr.c
 * @brief DPIVSTR - Pivot structure (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dpivstr_(int *n, int *ipiv, int *perm, int *num_swaps) {
  if (*n <= 0)
    return;

  for (int i = 0; i < *n; i++) {
    perm[i] = i + 1;
  }

  *num_swaps = 0;
  for (int i = 0; i < *n; i++) {
    int k = ipiv[i] - 1;
    if (k != i) {
      int temp = perm[i];
      perm[i] = perm[k];
      perm[k] = temp;
      (*num_swaps)++;
    }
  }
}


