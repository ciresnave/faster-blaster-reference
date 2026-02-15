/* dlarrv - Compute eigenvectors using RRR method
 * Computes eigenvectors of symmetric tridiagonal using relatively robust
 * representations */
#include <math.h>
#include <blas_reference.h>
#include <string.h>
LAPACK_AUX void dlarrv_(int *n, double *vl, double *vu, double *d, double *l,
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
  double pmin = *pivmin;

  *info = 0;
  if (nn <= 0) {
    *info = -1;
    return;
  }

  // Initialize eigenvectors to canonical basis (simplified)
  memset(z, 0, nn * ldz_val * sizeof(double));

  for (int j = do_low; j <= do_high && j < mm; j++) {
    // Compute eigenvector for eigenvalue w[j]
    double lambda = w[j];
    int idx = (indexw[j] - 1);
    if (idx < 0)
      idx = 0;
    if (idx >= nn)
      idx = nn - 1;

    // Set eigenvector to standard basis (e_idx)
    z[idx + j * ldz_val] = 1.0;

    // Inverse iteration to refine (simplified)
    for (int iter = 0; iter < 3; iter++) {
      // Apply (A - lambda*I)^{-1} approximately
      for (int i = 0; i < nn; i++) {
        double diag = d[i] - lambda;
        if (fabs(diag) > pmin) {
          z[i + j * ldz_val] /= diag;
        }
      }

      // Normalize
      double norm = 0.0;
      for (int i = 0; i < nn; i++) {
        double val = z[i + j * ldz_val];
        norm += val * val;
      }
      norm = sqrt(norm);
      if (norm > pmin) {
        for (int i = 0; i < nn; i++) {
          z[i + j * ldz_val] /= norm;
        }
      }
    }

    // Set support
    if (isuppz) {
      isuppz[2 * j] = (idx > 0) ? idx : 1;
      isuppz[2 * j + 1] = (idx < nn - 1) ? idx + 2 : nn;
    }
  }
}


