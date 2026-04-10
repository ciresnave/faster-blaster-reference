/**
 * SLAPY2 - Return sqrt(x^2 + y^2) avoiding overflow/underflow (single
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2), taking care not to cause unnecessary overflow.
 */

#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT float slapy2_(float *x, float *y) {
    if (isnan(*x)) {
        return *x;
    }
    if (isnan(*y)) {
        return *y;
    }

  float xabs = fabsf(*x);
  float yabs = fabsf(*y);
  float w;
  float z;

  if (xabs > yabs) {
    w = xabs;
    z = yabs;
  } else {
    w = yabs;
    z = xabs;
  }

  if (z == 0.0F || w > FLT_MAX) {
      return w;
  }

  float ratio = z / w;
  return w * sqrtf(1.0F + (ratio * ratio));
}
