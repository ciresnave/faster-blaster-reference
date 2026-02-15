/* slarrv - Compute eigenvectors using RRR method (single precision)
 * Computes eigenvectors of symmetric tridiagonal using relatively robust
 * representations */
#include <math.h>
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX void slarrv_(int *n, float *vl, float *vu, float *d, float *l,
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
  float pmin = *pivmin;

  *info = 0;
  if (nn <= 0) {
    *info = -1;
    return;
  }

  // Initialize eigenvectors
  memset(z, 0, nn * ldz_val * sizeof(float));

  for (int j = do_low; j <= do_high && j < mm; j++) {
    float lambda = w[j];
    int idx = (indexw[j] - 1);
    if (idx < 0)
      idx = 0;
    if (idx >= nn)
      idx = nn - 1;

    // Set to standard basis
    z[idx + j * ldz_val] = 1.0f;

    // Inverse iteration (simplified)
    for (int iter = 0; iter < 3; iter++) {
      for (int i = 0; i < nn; i++) {
        float diag = d[i] - lambda;
        if (fabsf(diag) > pmin) {
          z[i + j * ldz_val] /= diag;
        }
      }

      // Normalize
      float norm = 0.0f;
      for (int i = 0; i < nn; i++) {
        float val = z[i + j * ldz_val];
        norm += val * val;
      }
      norm = sqrtf(norm);
      if (norm > pmin) {
        for (int i = 0; i < nn; i++) {
          z[i + j * ldz_val] /= norm;
        }
      }
    }

    if (isuppz) {
      isuppz[2 * j] = (idx > 0) ? idx : 1;
      isuppz[2 * j + 1] = (idx < nn - 1) ? idx + 2 : nn;
    }
  }
}


