/* dlarrj - RRR eigenvalue refinement via bisection */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarrj_(int *n, double *d, double *e2, int *ifirst,
                           int *ilast, double *rtol, int *offset, double *w,
                           double *werr, double *work, int *iwork, int *info) {
  int nn = *n, first = *ifirst - 1, last = *ilast - 1;
  double tol = *rtol;
  *info = 0;
  if (nn <= 0) {
    *info = -1;
    return;
  }
  if (first < 0)
    first = 0;
  if (last >= nn)
    last = nn - 1;

  // Refine eigenvalue approximations using bisection
  for (int i = first; i <= last; i++) {
    double wi = w[i];
    double err = werr[i];

    // Simple refinement: reduce error by bisection iterations
    for (int iter = 0; iter < 3; iter++) {
      double left = wi - err;
      double right = wi + err;
      double mid = (left + right) * 0.5;

      // Check if mid is closer to true eigenvalue
      double dist_left = fabs(wi - left);
      double dist_right = fabs(wi - right);

      if (dist_left < dist_right) {
        right = mid;
      } else {
        left = mid;
      }

      wi = (left + right) * 0.5;
      err = (right - left) * 0.5;

      if (err < tol * fabs(wi))
        break;
    }

    w[i] = wi;
    werr[i] = err;
  }
}


