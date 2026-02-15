/* slarrx - Extra eigenvalue refinement via bisection (single precision)
 * Refines eigenvalue approximation using additional bisection */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarrx_(float *d0, float *d1, float *d2, float *e0,
                           float *e1, float *pivmin, float *atol, float *btol,
                           float *wl, float *wu, int *itmax, int *iter,
                           float *werr, float *work, int *iwork, int *info) {
  float lower = *wl;
  float upper = *wu;
  float abs_tol = *atol;
  float rel_tol = *btol;
  float pmin = *pivmin;
  int max_iter = *itmax;

  *info = 0;

  // Refine eigenvalue in [wl,wu] using bisection
  for (int i = 0; i < max_iter; i++) {
    float mid = (lower + upper) * 0.5f;
    float err = (upper - lower) * 0.5f;

    // Check convergence
    if (err < abs_tol + rel_tol * fabsf(mid) || err < pmin) {
      *iter = i;
      *werr = err;
      return;
    }

    // Choose next interval
    float val = *d0 - mid;
    if (val > 0.0f) {
      upper = mid;
    } else {
      lower = mid;
    }
  }

  *iter = max_iter;
  *werr = (upper - lower) * 0.5f;
}


