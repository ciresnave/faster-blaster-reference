/* sgivnm - Generate Givens rotation with overflow-safe norm computation (float)
 * Computes c, s, r such that [ c s ]*[a] = [r] with proper scaling to avoid
 * overflow */
#include <blas_reference.h>
#include <float.h>
#include <math.h>

LAPACK_KERNEL void sgivnm_(float *a, float *b, float *c, float *s, float *r) {
  float abs_a = fabsf(*a);
  float abs_b = fabsf(*b);

  /* Handle zero cases */
  if (abs_b == 0.0f) {
    *c = 1.0f;
    *s = 0.0f;
    *r = *a;
    return;
  }

  if (abs_a == 0.0f) {
    *c = 0.0f;
    *s = 1.0f;
    *r = *b;
    return;
  }

  /* Overflow-safe computation using scaling */
  float scale = (abs_a > abs_b) ? abs_a : abs_b;
  float scale_a = *a / scale;
  float scale_b = *b / scale;

  /* Compute norm with scaled values */
  float norm = sqrtf(scale_a * scale_a + scale_b * scale_b);
  *r = scale * norm;

  /* Preserve sign of r based on larger magnitude input */
  if (abs_a > abs_b && *a < 0.0f) {
    *r = -*r;
  } else if (abs_b >= abs_a && *b < 0.0f) {
    *r = -*r;
  }

  /* Compute Givens rotation coefficients */
  *c = *a / *r;
  *s = *b / *r;
}

