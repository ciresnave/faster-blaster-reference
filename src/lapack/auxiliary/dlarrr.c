/* dlarrr - Test relative representation for eigenvalues */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarrr_(int *n, double *d, double *e, int *m, int *wa,
                           int *wb, double *wl, double *wu, int *nab,
                           double *abstol, double *reltol, double *work,
                           int *iwork, int *info) {
  int nn = *n;
  double lower = *wl;
  double upper = *wu;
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
    double center = d[i];
    double radius = 0.0;

    if (i > 0) {
        radius += fabs(e[i - 1]);
    }
    if (i < nn - 1) {
        radius += fabs(e[i]);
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
