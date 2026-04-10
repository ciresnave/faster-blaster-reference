/**
 * DLAPY2 - Return sqrt(x^2 + y^2) avoiding overflow/underflow (double
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2), taking care not to cause unnecessary overflow.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT double dlapy2_(double *x, double *y) {
    if (isnan(*x)) {
        return *x;
    }
    if (isnan(*y)) {
        return *y;
    }

  double xabs = fabs(*x);
  double yabs = fabs(*y);
  double w;
  double z;

  if (xabs > yabs) {
    w = xabs;
    z = yabs;
  } else {
    w = yabs;
    z = xabs;
  }

  if (z == 0.0 || w > DBL_MAX) {
      return w;
  }

  double ratio = z / w;
  return w * sqrt(1.0 + (ratio * ratio));
}
