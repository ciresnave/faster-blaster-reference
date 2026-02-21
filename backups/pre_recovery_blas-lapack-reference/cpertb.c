/**
#include "blas_complex.h"
 * @file cpertb.c
 * @brief CPERTB - Perturb complex band matrix
 * Applies small perturbation to band matrix for numerical stability
 */
LAPACK_AUX void cpertb_(int *n, int *kd, float *ab, int *ldab,
                           float *delta) {
  if (!ab || !delta)
    return;
  if (*n <= 0)
    return;

  int nn = *n;
  int k = *kd;
  float pert = *delta;

  // Apply small perturbation to diagonal elements
  for (int j = 0; j < nn; j++) {
    int diag_idx = 2 * (k + j * (*ldab)); // Complex: 2 floats per element
    ab[diag_idx] += pert;                 // Real part
    // Imaginary part unchanged: ab[diag_idx + 1]
  }
}



