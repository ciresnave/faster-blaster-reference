/**
 * @file cbcon.c
 * @brief CBCON: compute scaling factors for matrix balance
 */

#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void cbcon_ref(int n, const float *scale, int m, float *cond) {
  /* Compute condition number estimate based on scaling factors */
  if (n <= 0 || m <= 0)
    return;

  float smin = scale[0];
  float smax = scale[0];

  for (int i = 0; i < n && i < m; i++) {
    if (scale[i] < smin)
      smin = scale[i];
    if (scale[i] > smax)
      smax = scale[i];
  }

  if (smin > 0.0f) {
    *cond = smax / smin;
  } else {
    *cond = 1.0e+10f;
  }
}


