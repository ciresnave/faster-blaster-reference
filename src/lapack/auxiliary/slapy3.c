/**
 * SLAPY3 - Return sqrt(x^2 + y^2 + z^2) avoiding overflow/underflow (single
 * precision)
 *
 * PURPOSE:
 * Returns sqrt(x**2+y**2+z**2), taking care not to cause unnecessary overflow.
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX float slapy3_(float *x, float *y, float *z) {
  float xabs = fabsf(*x);
  float yabs = fabsf(*y);
  float zabs = fabsf(*z);
  float w = xabs;

  if (yabs > w)
    w = yabs;
  if (zabs > w)
    w = zabs;

  if (w == 0.0f) {
    return xabs + yabs + zabs;
  }

  float x_w = xabs / w;
  float y_w = yabs / w;
  float z_w = zabs / w;
  return w * sqrtf(x_w * x_w + y_w * y_w + z_w * z_w);
}


