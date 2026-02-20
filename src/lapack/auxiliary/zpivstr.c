#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
/**  * @file zpivstr.c  * @brief ZPIVSTR - Complex pivot structure (double
 * precision)  * Analyzes pivot structure for double_complex matrices  */
LAPACK_AUX void zpivstr_(int *n, int *ipiv, int *perm, int *num_swaps) {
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
  for (int i = 0; i < nn; i++) {
    perm[i] = i + 1;
  }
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

