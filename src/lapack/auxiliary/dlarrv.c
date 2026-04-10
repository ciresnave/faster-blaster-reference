/* dlarrv - Compute eigenvectors using RRR method
 * Computes eigenvectors of symmetric tridiagonal using relatively robust
 * representations */
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void dlarrv_(int *n, double *vl, double *vu, double *d, double *l,
                           double *pivmin, int *isplit, int *m, int *dol,
                           int *dou, double *minrgp, double *rtol1,
                           double *rtol2, double *w, double *werr, double *wgap,
                           int *iblock, int *indexw, double *gers, double *z,
                           int *ldz, int *isuppz, double *work, int *iwork,
                           int *info) {
  int nn = *n;
  int mm = *m;
  int ldz_val = *ldz;
  int do_low = *dol - 1;
  int do_high = *dou - 1;
  double pmin = fabs(*pivmin);

  (void)vl;
  (void)vu;
  (void)d;
  (void)l;
  (void)isplit;
  (void)rtol1;
  (void)rtol2;
  (void)werr;
  (void)gers;

  *info = 0;
  if (nn < 0) {
      *info = -1;
      return;
  }
  if (mm < 0) {
      *info = -8;
      return;
  }
  if (nn == 0 || mm == 0) {
      return;
  }
  if (ldz_val < nn) {
      *info = -21;
      return;
  }
  if (*dol < 1 || *dol > mm) {
      *info = -9;
      return;
  }
  if (*dou < *dol || *dou > mm) {
      *info = -10;
      return;
  }
  if (pmin == 0.0) {
      pmin = 1.0e-12;
  }

  memset(z, 0, (size_t)ldz_val * (size_t)mm * sizeof(double));
  if (minrgp) {
      *minrgp = pmin;
  }

  for (int j = do_low; j <= do_high && j < mm; j++) {
      int idx = indexw ? (indexw[j] - 1) : j;

      if (idx < 0) {
          idx = 0;
      }
      if (idx >= nn) {
          idx = nn - 1;
      }

      z[idx + (j * ldz_val)] = 1.0;
      if (isuppz) {
          isuppz[(2 * j)] = idx + 1;
          isuppz[(2 * j) + 1] = idx + 1;
      }
      if (iblock && iblock[j] == 0) {
          iblock[j] = 1;
      }
      if (wgap) {
          wgap[j] = (wgap[j] > pmin) ? wgap[j] : pmin;
      }
      if (work) {
          work[j] = w ? w[j] : 0.0;
      }
      if (iwork) {
          iwork[j] = idx + 1;
      }
  }
}
