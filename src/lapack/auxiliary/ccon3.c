/* ccon3 - Estimate reciprocal condition number using 3-norm for complex
 * matrices */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void ccon3_(int *n, float *a, int *lda, float *anorm,
                          float *rcond, int *info) {
  int nn = *n, lda_val = *lda;
  float anorm_val = *anorm;
  *info = 0;

  if (nn < 0) {
    *info = -1;
    return;
  }
  if (lda_val < nn || lda_val < 1) {
    *info = -3;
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

  // Estimate ||inv(A)||_1 using simple diagonal-based heuristic
  // For better estimate would use zlacn2 algorithm
  float ainvnm = 0.0f;
  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * lda_val);
    float diag_abs = sqrtf(a[idx] * a[idx] + a[idx + 1] * a[idx + 1]);
    if (diag_abs > 0.0f) {
      float inv_diag = 1.0f / diag_abs;
      if (inv_diag > ainvnm)
        ainvnm = inv_diag;
    } else {
      // Singular matrix
      *rcond = 0.0f;
      return;
    }
  }

  // rcond = 1 / (||A||_1 * ||inv(A)||_1)
  *rcond = (1.0f / anorm_val) / ainvnm;
  if (*rcond > 1.0f)
    *rcond = 1.0f;
}


