/* slaser - Blocked Householder transformation for Hessenberg reduction */
#include <math.h>
#include <blas_reference.h>
LAPACK_AUX void slaser_(int *m, int *n, int *nb, int *j1, float *alpha,
                           float *beta, float *y, int *ldy, float *lh,
                           int *ldlh, float *wh, int *ldwh, float *wk,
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
    float col_norm = 0.0f;
    for (int i = j + 1; i < mm; i++) {
      float val = y[i + j * ldyy];
      col_norm += val * val;
    }
    col_norm = sqrtf(col_norm);

    if (col_norm > 0.0f) {
      float alpha_j = y[(j + 1) + j * ldyy];
      float beta_j = sqrtf(alpha_j * alpha_j + col_norm * col_norm);
      if (alpha_j < 0.0f)
        beta_j = -beta_j;

      float tau = (beta_j - alpha_j) / beta_j;
      float scale = 1.0f / (alpha_j - beta_j);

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


