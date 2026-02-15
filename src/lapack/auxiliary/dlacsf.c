/* dlacsf - Compute scaling factors from diagonal elements */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void dlacsf_(int *n, double *d, double *s, int *info) {
  int nn = *n;
  *info = 0;

  if (nn < 0) {
    *info = -1;
    return;
  }

  if (nn == 0)
    return;

  for (int i = 0; i < nn; i++) {
    double scale = fabs(d[i]);
    if (scale > 0.0) {
      s[i] = 1.0 / sqrt(scale);
    } else {
      s[i] = 1.0;
    }
  }
}


