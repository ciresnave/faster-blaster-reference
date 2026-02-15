/* dlarrl - Compute eigenvalue lower bound using representation shift
 * Returns lower bound for eigenvalue cluster */
#include <math.h>
LAPACK_AUX void dlarrl_(int *n, double *d, double *l, double *ld2,
                           double *pivmin, double *sigma, double *reltol,
                           double *w) {
  int nn = *n;
  double sig = *sigma;
  double pmin = *pivmin;
  double tol = *reltol;

  if (nn <= 0) {
    *w = sig;
    return;
  }

  // Compute lower bound using shifted representation
  // Start from sigma and adjust by diagonal contribution
  double bound = sig;

  for (int i = 0; i < nn; i++) {
    // Contribution from diagonal element
    double di = d[i] - sig;

    // Contribution from off-diagonal
    if (i > 0 && fabs(l[i - 1]) > pmin) {
      di -= (l[i - 1] * l[i - 1]) / (d[i - 1] - sig);
    }

    if (di < bound)
      bound = di;
  }

  *w = sig + bound;
}


