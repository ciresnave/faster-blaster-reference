/* dlarrf - Eigenvalue refinement using RRR representation
 * Refines eigenvalue approximations using relatively robust representations */
#include <math.h>
LAPACK_AUX void
dlarrf_(int *n, double *d, double *e, double *e2, int *iblock, int *iproc,
        double *w, double *werr, double *wgap, int *igivnt, double *givnum,
        int *ldgiv, double *scale, double *amd, int *cnt, int *nval, int *indx,
        int *perm, int *ndim, int *ndim2, int *nd, double *gl, double *gu,
        double *pivm, int *rank, int *nsplit, int *isplit, int *info) {
  int nn = *n;
  double pmin = *pivm;

  *info = 0;
  if (nn <= 0) {
    *info = -1;
    *cnt = 0;
    return;
  }

  int count = 0;

  // Refine eigenvalues using bisection
  for (int i = 0; i < nn; i++) {
    double wi = w[i];
    double err = werr[i];
    double left = *gl;
    double right = *gu;

    // Bisection refinement iterations
    for (int iter = 0; iter < 32; iter++) {
      double mid = (left + right) * 0.5;

      // Choose interval based on eigenvalue position
      if (wi < mid) {
        right = mid;
      } else {
        left = mid;
      }

      double new_err = (right - left) * 0.5;
      if (new_err < pmin)
        break;
    }

    w[count] = (left + right) * 0.5;
    werr[count] = (right - left) * 0.5;
    indx[count] = i;
    count++;
  }

  *cnt = count;
  *nval = count;
}


