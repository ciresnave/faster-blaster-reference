/* slaidx - Find index of maximum absolute value in single precision vector */
#include <math.h>

LAPACK_AUX
int slaidx_(int *n, float *x, int *incx) {
  int nn = *n, incx_val = *incx;

  if (nn < 1 || incx_val <= 0)
    return 0;
  if (nn == 1)
    return 1;

  int max_idx = 0;
  float max_val = fabsf(x[0]);
  int ix = 0;

  for (int i = 1; i < nn; i++) {
    ix += incx_val;
    float abs_val = fabsf(x[ix]);
    if (abs_val > max_val) {
      max_val = abs_val;
      max_idx = i;
    }
  }

  return max_idx + 1; // Return 1-based index
}


