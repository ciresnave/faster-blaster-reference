/**
 * DLAPY2 - Return sqrt(x^2 + y^2) avoiding overflow/underflow (double
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2), taking care not to cause unnecessary overflow.
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dlapy2_(double *x, double *y) {
  double xabs = fabs(*x);
  double yabs = fabs(*y);
  double w, z;

  if (xabs > yabs) {
    w = xabs;
    z = yabs;
  } else {
    w = yabs;
    z = xabs;
  }

  if (z == 0.0) {
    return w;
  }

  double ratio = z / w;
  return w * sqrt(1.0 + ratio * ratio);
}

/* dlapy2: no-underscore C alias for Fortran-convention dlapy2_ */
double dlapy2(double *x, double *y) {
    return dlapy2_(x, y);
}
