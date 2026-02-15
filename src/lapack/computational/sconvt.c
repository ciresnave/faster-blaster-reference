/* sconvt - Convergence test for iterative algorithms
 * Tests convergence criteria: ||x_new - x_old|| / ||x_new|| < tolerance */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern void saxpy_(int *, float *, float *, int *, float *, int *);
extern float snrm2_(int *, float *, int *);

LAPACK_KERNEL void sconvt_(int *n, float *x, int *incx, float *h, int *inch, float *y,
             int *incy, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*n < 0) {
    *info = -1;
    return;
  }
  if (*incx <= 0) {
    *info = -3;
    return;
  }
  if (*inch <= 0) {
    *info = -5;
    return;
  }
  if (*incy <= 0) {
    *info = -7;
    return;
  }
  if (*n == 0)
    return;

  /* Compute convergence test: ||x - h|| / (||x|| + eps) < tol
   * x = current iterate, h = previous iterate, y = output (0 = converged, 1 =
   * not converged) */

  float eps = FLT_EPSILON;
  float tol = sqrtf(eps); /* Typical convergence tolerance */

  /* Compute difference norm ||x - h|| */
  float diff_norm = 0.0f;
  for (int i = 0; i < *n; i++) {
    float diff = x[i * (*incx)] - h[i * (*inch)];
    diff_norm += diff * diff;
  }
  diff_norm = sqrtf(diff_norm);

  /* Compute current norm ||x|| */
  float x_norm = 0.0f;
  for (int i = 0; i < *n; i++) {
    float xi = x[i * (*incx)];
    x_norm += xi * xi;
  }
  x_norm = sqrtf(x_norm);

  /* Test convergence */
  float relative_change = diff_norm / (x_norm + eps);

  /* Return result in y[0]: 0 if converged, 1 if not */
  if (relative_change < tol) {
    y[0] = 0.0f; /* Converged */
  } else {
    y[0] = 1.0f; /* Not converged */
  }
}

