/* dlaser - Blocked Householder transformation for Hessenberg reduction */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void dlaser_(int *m, int *n, int *nb, int *j1, double *alpha,
                           double *beta, double *y, int *ldy, double *lh,
                           int *ldlh, double *wh, int *ldwh, double *wk,
                           int *ldwk) {
  if (*m <= 0 || *n <= 0)
    return;
  if (!alpha || !beta || !y || !lh || !wh || !wk)
    return;

  int mm = *m, nn = *n, nbb = *nb, j_one = *j1;
  int ldyy = *ldy, ldlhh = *ldlh, ldwhh = *ldwh, ldwkk = *ldwk;

  // Apply blocked Householder transformations
  for (int j = 0; j < nbb && j < nn; j++) {
    // Compute Householder vector for column j
    double col_norm = 0.0;
    for (int i = j + 1; i < mm; i++) {
      double val = y[i + j * ldyy];
      col_norm += val * val;
    }
    col_norm = sqrt(col_norm);

    if (col_norm > 0.0) {
      double alpha_j = y[(j + 1) + j * ldyy];
      double beta_j = sqrt(alpha_j * alpha_j + col_norm * col_norm);
      if (alpha_j < 0.0)
        beta_j = -beta_j;

      double tau = (beta_j - alpha_j) / beta_j;
      double scale = 1.0 / (alpha_j - beta_j);

      // Store in output
      alpha[j] = alpha_j;
      beta[j] = beta_j;

      // Scale remaining elements
      for (int i = j + 2; i < mm; i++) {
        y[i + j * ldyy] *= scale;
      }
    }
  }
}


