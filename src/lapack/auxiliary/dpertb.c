/**
 * @file dpertb.c
 * @brief DPERTB - Perturbation bound (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dpertb_(int *n, double *d, double *e, double *sep,
                           double *bound) {
  if (*n <= 0)
    return;

  int nn = *n;
  double eps = 2.220446049250313e-16;

  double tnorm = 0.0;
  for (int i = 0; i < nn; i++) {
    double sum = fabs(d[i]);
    if (i > 0)
      sum += fabs(e[i - 1]);
    if (i < nn - 1)
      sum += fabs(e[i]);
    if (sum > tnorm)
      tnorm = sum;
  }

  *bound = eps * tnorm / ((*sep > eps) ? *sep : eps);
}


