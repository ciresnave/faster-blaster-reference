/* slassq2 - Compute sum of squares for Euclidean norm (single precision) */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL void slassq2_(int *n, float *x, int *incx, float *scale, float *sumsq) {
  if (!x || *n <= 0)
    return;

  int nn = *n;
  int inc = *incx;
  float scl = *scale;
  float ssq = *sumsq;

  for (int i = 0; i < nn; i++) {
    float absxi = fabsf(x[i * inc]);
    if (absxi > 0.0f) {
      if (scl < absxi) {
        ssq = 1.0f + ssq * (scl / absxi) * (scl / absxi);
        scl = absxi;
      } else {
        ssq = ssq + (absxi / scl) * (absxi / scl);
      }
    }
  }

  *scale = scl;
  *sumsq = ssq;
}

