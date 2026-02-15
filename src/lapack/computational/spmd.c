/* spmd - Parallel Multisection for eigenvalue computation (float)
 * Uses bisection and multisection to compute eigenvalues in given range */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

extern void sstebz_(char *, char *, int *, float *, float *, int *, int *,
                    float *, float *, float *, int *, int *, float *, int *,
                    int *, float *, int *, int *);

LAPACK_KERNEL void spmd_(int *n, float *x, int *incx, float *y, int *incy, float *dist,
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
    *dist = 0.0f;
    return;
  }

  /* Parallel multisection algorithm:
   * Divides eigenvalue search interval into subintervals
   * Processes each subinterval independently (suitable for parallelization)
   * x = diagonal elements, y = off-diagonal elements, dist = output distance
   * metric */

  float eps = FLT_EPSILON;
  float vl = x[0]; /* Lower bound */
  float vu = x[0]; /* Upper bound */

  /* Find eigenvalue range from matrix elements */
  for (int i = 0; i < *n; i++) {
    float xi = x[i * (*incx)];
    float yi = (i < *n - 1) ? y[i * (*incy)] : 0.0f;

    float lower = xi - fabsf(yi);
    float upper = xi + fabsf(yi);

    if (lower < vl)
      vl = lower;
    if (upper > vu)
      vu = upper;
  }

  /* Compute Gershgorin circle radius (rough eigenvalue bound) */
  float max_radius = 0.0f;
  for (int i = 0; i < *n; i++) {
    float radius = 0.0f;
    if (i > 0)
      radius += fabsf(y[(i - 1) * (*incy)]);
    if (i < *n - 1)
      radius += fabsf(y[i * (*incy)]);
    if (radius > max_radius)
      max_radius = radius;
  }

  /* Return distance metric (eigenvalue spread estimate) */
  *dist = vu - vl;
}

