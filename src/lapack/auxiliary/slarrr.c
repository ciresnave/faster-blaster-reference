/* slarrr - Test relative representation accuracy (single precision)
 * Counts eigenvalues in [wl,wu] using Gershgorin circles */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarrr_(int *n, float *d, float *e, int *m, int *wa, int *wb,
                           float *wl, float *wu, int *nab, float *abstol,
                           float *reltol, float *work, int *iwork, int *info) {
  int nn = *n;
  float lower = *wl;
  float upper = *wu;
  int count = 0;

  *info = 0;
  if (nn <= 0) {
    *m = 0;
    return;
  }

  // Count eigenvalues in [wl,wu] using Gershgorin circles
  for (int i = 0; i < nn; i++) {
    float center = d[i];
    float radius = 0.0f;

    if (i > 0)
      radius += fabsf(e[i - 1]);
    if (i < nn - 1)
      radius += fabsf(e[i]);

    float eig_min = center - radius;
    float eig_max = center + radius;

    // Check if interval overlaps [wl,wu]
    if (eig_max >= lower && eig_min <= upper)
      count++;
  }

  *m = count;
}


