/**
 * SLAPY2 - Return sqrt(x^2 + y^2) avoiding overflow/underflow (single
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2), taking care not to cause unnecessary overflow.
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT float slapy2_(float *x, float *y) {
  float xabs = fabsf(*x);
  float yabs = fabsf(*y);
  float w, z;

  if (xabs > yabs) {
    w = xabs;
    z = yabs;
  } else {
    w = yabs;
    z = xabs;
  }

  if (z == 0.0f) {
    return w;
  }

  float ratio = z / w;
  return w * sqrtf(1.0f + ratio * ratio);
}

/* slapy2: no-underscore C alias for Fortran-convention slapy2_ */
float slapy2(float *x, float *y) {
    return slapy2_(x, y);
}
