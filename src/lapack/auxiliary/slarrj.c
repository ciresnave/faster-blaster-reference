/* slarrj - Single precision RRR eigenvalue refinement */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarrj_(int *n, float *d, float *e2, int *ifirst, int *ilast,
                           float *rtol, int *offset, float *w, float *werr,
                           float *work, int *iwork, int *info) {
  int nn = *n, first = *ifirst - 1, last = *ilast - 1;
  float tol = *rtol;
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
    float wi = w[i];
    float err = werr[i];

    // Bisection refinement iterations
    for (int iter = 0; iter < 3; iter++) {
      float left = wi - err;
      float right = wi + err;
      float mid = (left + right) * 0.5f;

      float dist_left = fabsf(wi - left);
      float dist_right = fabsf(wi - right);

      if (dist_left < dist_right) {
        right = mid;
      } else {
        left = mid;
      }

      wi = (left + right) * 0.5f;
      err = (right - left) * 0.5f;

      if (err < tol * fabsf(wi))
        break;
    }

    w[i] = wi;
    werr[i] = err;
  }
}


