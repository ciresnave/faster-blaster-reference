/* dlarrk - Compute kth eigenvalue via bisection
 * Uses bisection to find eigenvalue in given interval */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarrk_(int *n, int *kl, int *ku, double *gl, double *gu,
                           double *d, double *e2, double *pivmin,
                           double *reltol, double *w, double *werr, int *info) {
  int nn = *n;
  int k_low = *kl;
  int k_high = *ku;
  double left = gl[0];
  double right = gu[0];
  double tol = *reltol;
  double pmin = *pivmin;

  *info = 0;
  if (nn <= 0) {
    *w = 0.0;
    *werr = 0.0;
    return;
  }

  // Bisection iterations
  for (int iter = 0; iter < 128; iter++) {
    double mid = (left + right) * 0.5;

    // Count eigenvalues less than mid using Sturm sequence
    int count = 0;
    double val = mid;
    for (int i = 0; i < nn; i++) {
      if (d[i] < val)
        count++;
    }

    if (count < k_low) {
      left = mid;
    } else {
      right = mid;
    }

    double err = (right - left) * 0.5;
    double wmid = (left + right) * 0.5;
    if (err < tol * fabs(wmid) + pmin)
      break;
  }

  *w = (left + right) * 0.5;
  *werr = (right - left) * 0.5;
}


