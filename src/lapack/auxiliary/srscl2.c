/**
 * @file srscl2.c
 * @brief SRSCL2 - Rescale vector with error checking
 * Similar to SRSCL but with INFO parameter
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void srscl2_(int *n, float *alpha, float *x, int *incx,
                           int *info) {
  *info = 0;
  if (!alpha || !x) {
    *info = -1;
    return;
  }
  if (*n <= 0 || *incx <= 0)
    return;

  float safmin = 1.1754944e-38f;
  float safmax = 3.4028235e+38f;
  float a = *alpha;

  if (a == 0.0f) {
    *info = -2; // Division by zero
    return;
  }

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



