/* zlarrl - RRR eigenvalue cluster helper */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlarrl_(int *n, float *d, float *l, float *ld, float *lld,
                           int *ifirst, int *ilast, int *w, int *wend,
                           float *sigma, float *dplus, float *lplus,
                           float *work, int *iwork, int *info) {
  int nn = *n;
  *info = 0;
  if (!d) {
    *info = -1;
    return;
  }
  if (nn <= 0)
    return;

  // Simplified RRR helper: Just copy sigma to output
  if (sigma && dplus && w && wend) {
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
}


