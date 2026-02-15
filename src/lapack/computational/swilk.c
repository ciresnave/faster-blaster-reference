/* swilk - Compute Wilkinson shift for real single precision matrix
#include "blas_complex.h"
 * Computes the eigenvalue of trailing 2x2 block closest to corner element */
#include <blas_reference.h>
#include <float.h>
#include <math.h>
LAPACK_KERNEL void swilk_(char *side, char *uvs, int *m, int *n, float *c, float *v,
            float *pivot, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*side != 'L' && *side != 'R') {
    *info = -1;
    return;
  }
  if (*m < 2) {
    *info = -3;
    return;
  }
  if (*n < 1) {
    *info = -4;
    return;
  }

  /* Extract trailing 2x2 block from matrix c (stored column-major)
   * Assume c contains matrix, v is workspace, pivot is output */
  int nm1 = *m - 1;
  int nm2 = *m - 2;

  float a11 = c[nm2 + nm2 * (*m)];
  float a12 = c[nm2 + nm1 * (*m)];
  float a21 = c[nm1 + nm2 * (*m)];
  float a22 = c[nm1 + nm1 * (*m)];

  /* Compute eigenvalues of 2x2 block:
   * lambda = (trace ± sqrt(trace^2 - 4*det)) / 2 */
  float trace = a11 + a22;
  float det = a11 * a22 - a12 * a21;
  float disc = trace * trace - 4.0f * det;

  float shift;
  if (disc >= 0.0f) {
    float sqrt_disc = sqrtf(disc);
    float lambda1 = (trace + sqrt_disc) / 2.0f;
    float lambda2 = (trace - sqrt_disc) / 2.0f;

    /* Choose eigenvalue closer to a22 (Wilkinson shift) */
    float dist1 = fabsf(lambda1 - a22);
    float dist2 = fabsf(lambda2 - a22);
    shift = (dist1 < dist2) ? lambda1 : lambda2;
  } else {
    /* Complex eigenvalues - use real part */
    shift = trace / 2.0f;
  }

  /* Store shift in pivot output */
  if (pivot) {
    pivot[0] = shift;
  }
}

