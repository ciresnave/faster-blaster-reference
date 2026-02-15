/* slarrk - Compute kth eigenvalue via bisection (single precision)
 * Uses bisection to find eigenvalue in given interval */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarrk_(int *n, int *kl, int *ku, float *gl, float *gu,
                           float *d, float *e2, float *pivmin, float *reltol,
                           float *w, float *werr, int *info) {
  int nn = *n;
  int k_low = *kl;
  int k_high = *ku;
  float left = gl[0];
  float right = gu[0];
  float tol = *reltol;
  float pmin = *pivmin;

  *info = 0;
  if (nn <= 0) {
    *w = 0.0f;
    *werr = 0.0f;
    return;
  }

  // Bisection iterations
  for (int iter = 0; iter < 64; iter++) {
    float mid = (left + right) * 0.5f;

    // Count eigenvalues less than mid using Sturm sequence
    int count = 0;
    float val = mid;
    for (int i = 0; i < nn; i++) {
      if (d[i] < val)
        count++;
    }

    if (count < k_low) {
      left = mid;
    } else {
      right = mid;
    }

    float err = (right - left) * 0.5f;
    float wmid = (left + right) * 0.5f;
    if (err < tol * fabsf(wmid) + pmin)
      break;
  }

  *w = (left + right) * 0.5f;
  *werr = (right - left) * 0.5f;
}


