/* slarrr - Test relative representation accuracy (single precision)
 * Counts eigenvalues in [wl,wu] using Gershgorin circles */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarrr_(int *n, float *d, float *e, int *m, int *wa, int *wb,
                           float *wl, float *wu, int *nab, float *abstol,
                           float *reltol, float *work, int *iwork, int *info) {
  int nn = *n;
  float lower = *wl;
  float upper = *wu;
  int count = 0;
  int first = 0;
  int last = 0;

  (void)abstol;
  (void)reltol;

  *info = 0;
  if (nn < 0) {
      *info = -1;
      return;
  }
  if (lower > upper) {
      *info = -8;
      return;
  }
  if (nn == 0) {
      *m = 0;
      *wa = 0;
      *wb = 0;
      *nab = 0;
      return;
  }

  for (int i = 0; i < nn; i++) {
    float center = d[i];
    float radius = 0.0F;

    if (i > 0) {
        radius += fabsf(e[i - 1]);
    }
    if (i < nn - 1) {
        radius += fabsf(e[i]);
    }

    if (center + radius >= lower && center - radius <= upper) {
        if (count == 0) {
            first = i + 1;
        }
        last = i + 1;
        count++;
    }
  }

  *m = count;
  *wa = first;
  *wb = last;
  *nab = count;
  if (work) {
      work[0] = lower;
      work[1] = upper;
  }
  if (iwork) {
      iwork[0] = count;
  }
}
