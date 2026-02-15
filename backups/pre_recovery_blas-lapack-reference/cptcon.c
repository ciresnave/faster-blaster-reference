/* cptcon - Estimate reciprocal condition number of Hermitian positive definite
 * tridiagonal */
#include <math.h>

LAPACK_AUX void cptcon_(int *n, float *d, float *e, float *anorm,
                           float *rcond, float *work, int *info) {
  int nn = *n;
  float anorm_val = *anorm;
  *info = 0;

  if (nn < 0) {
    *info = -1;
    return;
  }
  if (anorm_val < 0.0f) {
    *info = -4;
    return;
  }

  *rcond = 0.0f;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }
  if (anorm_val == 0.0f) {
    return;
  }

  // Compute ||inv(A)||_1 estimate for tridiagonal matrix
  // Use simple bound based on diagonal dominance
  float ainvnm = 0.0f;
  for (int i = 0; i < nn; i++) {
    if (d[i] > 0.0f) {
      float sum = 1.0f / d[i];
      if (i > 0) {
        int idx_prev = 2 * (i - 1);
        float e_abs = sqrtf(e[idx_prev] * e[idx_prev] +
                            e[idx_prev + 1] * e[idx_prev + 1]);
        sum += e_abs / d[i];
      }
      if (i < nn - 1) {
        int idx_next = 2 * i;
        float e_abs = sqrtf(e[idx_next] * e[idx_next] +
                            e[idx_next + 1] * e[idx_next + 1]);
        sum += e_abs / d[i];
      }
      if (sum > ainvnm)
        ainvnm = sum;
    } else {
      // Matrix not positive definite
      *rcond = 0.0f;
      return;
    }
  }

  *rcond = (1.0f / anorm_val) / ainvnm;
  if (*rcond > 1.0f)
    *rcond = 1.0f;
}


