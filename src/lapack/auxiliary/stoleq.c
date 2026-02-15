/* stoleq - Tolerance-based equality test */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void stoleq_(float *a, float *b, float *eps, int *result) {
  if (!a || !b || !eps || !result)
    return;

  // Check if |a - b| <= eps * max(|a|, |b|, 1.0)
  float diff = fabsf(*a - *b);
  float max_mag = fmaxf(fabsf(*a), fabsf(*b));
  if (max_mag < 1.0f)
    max_mag = 1.0f;

  float tol = (*eps) * max_mag;

  *result = (diff <= tol) ? 1 : 0;
}


