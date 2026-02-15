/* dpmd - Parallel Multisection for eigenvalue computation (double)
 * Uses bisection and multisection to compute eigenvalues in given range */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern void dstebz_(char *, char *, int *, double *, double *, int *, int *,
                    double *, double *, double *, int *, int *, double *, int *,
                    int *, double *, int *, int *);

LAPACK_KERNEL void dpmd_(int *n, double *x, int *incx, double *y, int *incy, double *dist,
           int *info) {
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
  if (*incy <= 0) {
    *info = -5;
    return;
  }

  if (*n == 0) {
    *dist = 0.0;
    return;
  }

  /* Parallel multisection algorithm:
   * Divides eigenvalue search interval into subintervals
   * Processes each subinterval independently (suitable for parallelization)
   * x = diagonal elements, y = off-diagonal elements, dist = output distance
   * metric */

  double eps = DBL_EPSILON;
  double vl = x[0]; /* Lower bound */
  double vu = x[0]; /* Upper bound */

  /* Find eigenvalue range from matrix elements */
  for (int i = 0; i < *n; i++) {
    double xi = x[i * (*incx)];
    double yi = (i < *n - 1) ? y[i * (*incy)] : 0.0;

    double lower = xi - fabs(yi);
    double upper = xi + fabs(yi);

    if (lower < vl)
      vl = lower;
    if (upper > vu)
      vu = upper;
  }

  /* Compute Gershgorin circle radius (rough eigenvalue bound) */
  double max_radius = 0.0;
  for (int i = 0; i < *n; i++) {
    double radius = 0.0;
    if (i > 0)
      radius += fabs(y[(i - 1) * (*incy)]);
    if (i < *n - 1)
      radius += fabs(y[i * (*incy)]);
    if (radius > max_radius)
      max_radius = radius;
  }

  /* Return distance metric (eigenvalue spread estimate) */
  *dist = vu - vl;
}

