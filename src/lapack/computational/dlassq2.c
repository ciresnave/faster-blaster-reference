/* dlassq2 - Compute sum of squares for Euclidean norm
 * Used in norm computations, returns scale and sumsq such that norm =
 * scale*sqrt(sumsq) */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void dlassq2_(int *n, double *x, int *incx, double *scale, double *sumsq) {
  if (!x || *n <= 0)
    return;

  int nn = *n;
  int inc = *incx;
  double scl = *scale;
  double ssq = *sumsq;

  for (int i = 0; i < nn; i++) {
    double absxi = fabs(x[i * inc]);
    if (absxi > 0.0) {
      if (scl < absxi) {
        ssq = 1.0 + ssq * (scl / absxi) * (scl / absxi);
        scl = absxi;
      } else {
        ssq = ssq + (absxi / scl) * (absxi / scl);
      }
    }
  }

  *scale = scl;
  *sumsq = ssq;
}

