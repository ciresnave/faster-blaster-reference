/* cberb - Compute componentwise relative backward error bound */
#include <float.h>
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void cberb_(int *n, int *nrhs, float *x, int *ldx, float *berr) {
  if (!x || !berr)
    return;
  if (*n <= 0 || *nrhs <= 0)
    return;

  int nn = *n, nrhss = *nrhs, ldxx = *ldx;
  float eps = FLT_EPSILON;

  // Compute backward error for each right-hand side
  for (int j = 0; j < nrhss; j++) {
    float max_err = 0.0f;

    for (int i = 0; i < nn; i++) {
      int idx = 2 * (i + j * ldxx);
      float xr = x[idx], xi = x[idx + 1];
      float xmag = fabsf(xr) + fabsf(xi);

      // Estimate backward error as eps * |x|
      float err = eps * xmag;
      if (err > max_err)
        max_err = err;
    }

    berr[j] = max_err;
  }
}


