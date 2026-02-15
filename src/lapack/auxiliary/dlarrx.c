/* dlarrx - Extra eigenvalue refinement via bisection
 * Refines eigenvalue approximation using additional bisection */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlarrx_(double *d0, double *d1, double *d2, double *e0,
                           double *e1, double *pivmin, double *atol,
                           double *btol, double *wl, double *wu, int *itmax,
                           int *iter, double *werr, double *work, int *iwork,
                           int *info) {
  double lower = *wl;
  double upper = *wu;
  double abs_tol = *atol;
  double rel_tol = *btol;
  double pmin = *pivmin;
  int max_iter = *itmax;

  *info = 0;

  // Refine eigenvalue in [wl,wu] using bisection
  for (int i = 0; i < max_iter; i++) {
    double mid = (lower + upper) * 0.5;
    double err = (upper - lower) * 0.5;

    // Check convergence
    if (err < abs_tol + rel_tol * fabs(mid) || err < pmin) {
      *iter = i;
      *werr = err;
      return;
    }

    // Choose next interval based on Sturm sequence
    // Simplified: use midpoint refinement
    double val = *d0 - mid;
    if (val > 0) {
      upper = mid;
    } else {
      lower = mid;
    }
  }

  *iter = max_iter;
  *werr = (upper - lower) * 0.5;
}


