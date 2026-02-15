/* dconvt - Convergence test for iterative algorithms (double precision)
 * Tests convergence criteria: ||x_new - x_old|| / ||x_new|| < tolerance */
#include <blas_reference.h>
#include <float.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

extern void daxpy_(int *, double *, double *, int *, double *, int *);
extern double dnrm2_(int *, double *, int *);

LAPACK_KERNEL void dconvt_(int *n, double *x, int *incx, double *h, int *inch, double *y,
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

  double eps = DBL_EPSILON;
  double tol = sqrt(eps); /* Typical convergence tolerance */

  /* Compute difference norm ||x - h|| */
  double diff_norm = 0.0;
  for (int i = 0; i < *n; i++) {
    double diff = x[i * (*incx)] - h[i * (*inch)];
    diff_norm += diff * diff;
  }
  diff_norm = sqrt(diff_norm);

  /* Compute current norm ||x|| */
  double x_norm = 0.0;
  for (int i = 0; i < *n; i++) {
    double xi = x[i * (*incx)];
    x_norm += xi * xi;
  }
  x_norm = sqrt(x_norm);

  /* Test convergence */
  double relative_change = diff_norm / (x_norm + eps);

  /* Return result in y[0]: 0 if converged, 1 if not */
  if (relative_change < tol) {
    y[0] = 0.0; /* Converged */
  } else {
    y[0] = 1.0; /* Not converged */
  }
}

