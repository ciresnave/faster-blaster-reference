/**
 * @file drscl.c
 * @brief DRSCL - Rescale vector: x := (1/alpha) * x (double)
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void drscl_(int *n, double *alpha, double *x, int *incx) {
  if (*n <= 0)
    return;

  double safmin = 2.2250738585072014e-308;
  double safmax = 1.7976931348623157e+308;
  double a = *alpha;
  double cden = a;
  double mul;
  int done = 0;

  while (!done) {
    double cden1 = cden * safmin;
    double cnum1 = 1.0 / safmax;

    if (fabs(cden1) > fabs(cnum1)) {
      mul = safmin;
      cden = cden1;
    } else {
      mul = 1.0 / cden;
      done = 1;
    }

    for (int i = 0; i < *n; i++) {
      x[i * (*incx)] *= mul;
    }
  }
}


