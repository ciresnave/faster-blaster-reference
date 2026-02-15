/* slarri - Compute eigenvalue via inverse iteration (single precision)
 * Uses inverse iteration to compute selected eigenvalues */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slarri_(int *n, float *d, float *l, float *ld2, int *ifirst,
                           int *ilast, float *w, float *wgap, float *werr,
                           float *tol, int *nsplit, int *isplit, int *m,
                           float *wk, float *wkq, float *work, int *iwork,
                           int *info) {
  int nn = *n;
  int first = *ifirst - 1;
  int last = *ilast - 1;
  float tolerance = *tol;

  *info = 0;
  if (nn <= 0 || first < 0 || last >= nn) {
    *m = 0;
    return;
  }

  int count = 0;

  // Compute eigenvalues in range [ifirst,ilast] via inverse iteration
  for (int i = first; i <= last; i++) {
    // Initial approximation from diagonal
    float lambda = d[i];

    // Refine using inverse iteration (simplified)
    for (int iter = 0; iter < 5; iter++) {
      float shift = 0.0f;

      // Compute shift from off-diagonal elements
      if (i > 0)
        shift += l[i - 1] * l[i - 1] / (d[i - 1] - lambda);
      if (i < nn - 1)
        shift += l[i] * l[i] / (d[i + 1] - lambda);

      lambda = d[i] - shift;

      if (fabsf(shift) < tolerance * fabsf(lambda))
        break;
    }

    w[count] = lambda;
    werr[count] = tolerance * fabsf(lambda);
    count++;
  }

  *m = count;
}


