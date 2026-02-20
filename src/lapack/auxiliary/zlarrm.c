/* zlarrm - RRR eigenvector helper */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlarrm_(int *n, float *d, float *e, int *ifirst, int *ilast,
                           int *w, int *wend, float *sigma, float *dplus,
                           float *lplus, float *work, int *iwork, int *info) {
  int nn = *n;
  *info = 0;
  if (!d) {
    *info = -1;
    return;
  }
  if (nn <= 0)
    return;

  // Simplified RRR helper: Copy d to dplus in specified range
  int first = *ifirst - 1;
  int last = *ilast - 1;
  if (first < 0)
    first = 0;
  if (last >= nn)
    last = nn - 1;

  for (int i = first; i <= last; i++) {
    if (i < nn && dplus) {
      dplus[i] = d[i];
    }
  }
}


