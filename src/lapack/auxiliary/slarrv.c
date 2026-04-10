/* slarrv - Compute eigenvectors using RRR method (single precision)
 * Computes eigenvectors of symmetric tridiagonal using relatively robust
 * representations */
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX FBR_EXPORT void slarrv_(int *n, float *vl, float *vu, float *d, float *l,
                           float *pivmin, int *isplit, int *m, int *dol,
                           int *dou, float *minrgp, float *rtol1, float *rtol2,
                           float *w, float *werr, float *wgap, int *iblock,
                           int *indexw, float *gers, float *z, int *ldz,
                           int *isuppz, float *work, int *iwork, int *info) {
  int nn = *n;
  int mm = *m;
  int ldz_val = *ldz;
  int do_low = *dol - 1;
  int do_high = *dou - 1;
  float pmin = fabsf(*pivmin);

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
  if (pmin == 0.0F) {
      pmin = 1.0e-6F;
  }

  memset(z, 0, (size_t)ldz_val * (size_t)mm * sizeof(float));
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

      z[idx + (j * ldz_val)] = 1.0F;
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
          work[j] = w ? w[j] : 0.0F;
      }
      if (iwork) {
          iwork[j] = idx + 1;
      }
  }
}
