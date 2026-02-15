/* slarrl - Compute eigenvalue lower bound using representation shift (single
 * precision) Returns lower bound for eigenvalue cluster */
#include <math.h>
LAPACK_AUX void slarrl_(int *n, float *d, float *l, float *ld2,
                           float *pivmin, float *sigma, float *reltol,
                           float *w) {
  int nn = *n;
  float sig = *sigma;
  float pmin = *pivmin;

  if (nn <= 0) {
    *w = sig;
    return;
  }

  // Compute lower bound using shifted representation
  float bound = sig;

  for (int i = 0; i < nn; i++) {
    float di = d[i] - sig;

    if (i > 0 && fabsf(l[i - 1]) > pmin) {
      di -= (l[i - 1] * l[i - 1]) / (d[i - 1] - sig);
    }

    if (di < bound)
      bound = di;
  }

  *w = sig + bound;
}


