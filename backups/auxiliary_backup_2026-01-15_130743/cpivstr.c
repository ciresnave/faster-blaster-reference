/**
#include "blas_complex.h"
 * @file cpivstr.c
 * @brief CPIVSTR - Complex pivot structure analysis
 * Analyzes pivot vector structure and computes permutation stride
 */
LAPACK_AUX void cpivstr_(int *n, int *ipiv, int *perm, int *num_swaps) {
  if (!ipiv || !perm) {
    if (num_swaps)
      *num_swaps = -1;
    return;
  }

  int nn = *n;
  if (nn <= 0) {
    *num_swaps = 0;
    return;
  }

  // Initialize permutation to identity
  for (int i = 0; i < nn; i++) {
    perm[i] = i + 1;
  }

  // Apply pivots and count swaps
  *num_swaps = 0;
  for (int i = 0; i < nn; i++) {
    int k = ipiv[i] - 1;
    if (k != i && k >= 0 && k < nn) {
      int temp = perm[i];
      perm[i] = perm[k];
      perm[k] = temp;
      (*num_swaps)++;
    }
  }
}



