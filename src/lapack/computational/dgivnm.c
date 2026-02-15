/* dgivnm - Generate Givens rotation with overflow-safe norm computation
 * (double) Computes c, s, r such that [ c s ]*[a] = [r] with proper scaling to
 * avoid overflow */
#include <blas_reference.h>
#include <float.h>
#include "../../../include/blas_attributes.h"
#include <math.h>

LAPACK_KERNEL void dgivnm_(double *a, double *b, double *c, double *s, double *r) {
  double abs_a = fabs(*a);
  double abs_b = fabs(*b);

  /* Handle zero cases */
  if (abs_b == 0.0) {
    *c = 1.0;
    *s = 0.0;
    *r = *a;
    return;
  }

  if (abs_a == 0.0) {
    *c = 0.0;
    *s = 1.0;
    *r = *b;
    return;
  }

  /* Overflow-safe computation using scaling */
  double scale = (abs_a > abs_b) ? abs_a : abs_b;
  double scale_a = *a / scale;
  double scale_b = *b / scale;

  /* Compute norm with scaled values */
  double norm = sqrt(scale_a * scale_a + scale_b * scale_b);
  *r = scale * norm;

  /* Preserve sign of r based on larger magnitude input */
  if (abs_a > abs_b && *a < 0.0) {
    *r = -*r;
  } else if (abs_b >= abs_a && *b < 0.0) {
    *r = -*r;
  }

  /* Compute Givens rotation coefficients */
  *c = *a / *r;
  *s = *b / *r;
}

