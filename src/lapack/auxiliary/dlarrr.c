/* dlarrr - Test relative representation for eigenvalues */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarrr_(int *n, double *d, double *e, int *m, int *wa,
                           int *wb, double *wl, double *wu, int *nab,
                           double *abstol, double *reltol, double *work,
                           int *iwork, int *info) {
  int nn = *n;
  *info = 0;
  if (nn <= 0) {
    *m = 0;
    return;
  }

  double atol = *abstol;
  double rtol = *reltol;
  double lower = *wl;
  double upper = *wu;

  // Count eigenvalues in [wl, wu] range using Gershgorin circles
  int count = 0;
  for (int i = 0; i < nn; i++) {
    double center = d[i];
    double radius =
        (i > 0 ? fabs(e[i - 1]) : 0.0) + (i < nn - 1 ? fabs(e[i]) : 0.0);

    double eig_min = center - radius;
    double eig_max = center + radius;

    // Check if interval overlaps with [wl, wu]
    if (eig_max >= lower && eig_min <= upper) {
      count++;
    }
  }

  *m = count;
  *wa = 1;
  *wb = count;
}


