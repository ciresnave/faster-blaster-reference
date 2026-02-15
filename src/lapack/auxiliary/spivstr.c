/**
 * @file spivstr.c
 * @brief SPIVSTR - Analyze pivot structure
 * Determines permutation structure from IPIV
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void spivstr_(int *n, int *ipiv, int *perm, int *num_swaps) {
  if (*n <= 0)
    return;

  // Initialize permutation to identity
  for (int i = 0; i < *n; i++) {
    perm[i] = i + 1; // 1-based
  }

  // Apply pivot swaps
  *num_swaps = 0;
  for (int i = 0; i < *n; i++) {
    int k = ipiv[i] - 1; // Convert to 0-based
    if (k != i) {
      int temp = perm[i];
      perm[i] = perm[k];
      perm[k] = temp;
      (*num_swaps)++;
    }
  }
}


