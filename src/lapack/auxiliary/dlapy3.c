/**
 * DLAPY3 - Return sqrt(x^2 + y^2 + z^2) avoiding overflow/underflow (double
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2+z**2), taking care not to cause unnecessary overflow.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT double dlapy3_(double *x, double *y, double *z) {
  double xabs = fabs(*x);
  double yabs = fabs(*y);
  double zabs = fabs(*z);
  double w = xabs;

  if (yabs > w) {
      w = yabs;
  }
  if (zabs > w) {
      w = zabs;
  }

  if (w == 0.0 || w > DBL_MAX) {
      return xabs + yabs + zabs;
  }

  double x_w = xabs / w;
  double y_w = yabs / w;
  double z_w = zabs / w;
  return w * sqrt((x_w * x_w) + (y_w * y_w) + (z_w * z_w));
}
