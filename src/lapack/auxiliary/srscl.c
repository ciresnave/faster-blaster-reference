/**
 * @file srscl.c
 * @brief SRSCL - Rescale vector: x := (1/alpha) * x
 * Multiplies an n-element vector x by the reciprocal of alpha, avoiding
 * overflow
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void srscl_(int *n, float *alpha, float *x, int *incx) {
  if (*n <= 0)
    return;

  float safmin = 1.1754944e-38f;
  float safmax = 3.4028235e+38f;
  float a = *alpha;
  float cden = a;
  float mul;
  int done = 0;

  while (!done) {
    float cden1 = cden * safmin;
    float cnum1 = 1.0f / safmax;

    if (fabsf(cden1) > fabsf(cnum1)) {
      mul = safmin;
      cden = cden1;
    } else {
      mul = 1.0f / cden;
      done = 1;
    }

    for (int i = 0; i < *n; i++) {
      x[i * (*incx)] *= mul;
    }
  }
}


