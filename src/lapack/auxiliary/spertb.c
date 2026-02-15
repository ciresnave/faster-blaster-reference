/**
 * @file spertb.c
 * @brief SPERTB - Perturbation bound computation
 * Computes perturbation bounds for eigenvalue problems
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void spertb_(int *n, float *d, float *e, float *sep,
                           float *bound) {
  if (*n <= 0)
    return;

  int nn = *n;
  float eps = 1.1920929e-07f;

  // Compute perturbation bound: ||delta lambda|| <= eps * ||T||
  // where T is tridiagonal with diagonal d and off-diagonal e

  float tnorm = 0.0f;
  for (int i = 0; i < nn; i++) {
    float sum = fabsf(d[i]);
    if (i > 0)
      sum += fabsf(e[i - 1]);
    if (i < nn - 1)
      sum += fabsf(e[i]);
    if (sum > tnorm)
      tnorm = sum;
  }

  // Bound estimate
  *bound = eps * tnorm / ((*sep > eps) ? *sep : eps);
}


