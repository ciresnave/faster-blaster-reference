/**
 * DLAPY3 - Return sqrt(x^2 + y^2 + z^2) avoiding overflow/underflow (double
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2+z**2), taking care not to cause unnecessary overflow.
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dlapy3_(double *x, double *y, double *z) {
  double xabs = fabs(*x);
  double yabs = fabs(*y);
  double zabs = fabs(*z);
  double w = xabs;

  if (yabs > w)
    w = yabs;
  if (zabs > w)
    w = zabs;

  if (w == 0.0) {
    return xabs + yabs + zabs;
  }

  double x_w = xabs / w;
  double y_w = yabs / w;
  double z_w = zabs / w;
  return w * sqrt(x_w * x_w + y_w * y_w + z_w * z_w);
}

/* dlapy3: no-underscore C alias for Fortran-convention dlapy3_ */
double dlapy3(double *x, double *y, double *z) {
    return dlapy3_(x, y, z);
}
