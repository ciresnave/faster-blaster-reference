/* cgecon - Estimate reciprocal condition number of general complex matrix */
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void cgecon_(char *norm, int *n, float *a, int *lda, float *anorm,
                           float *rcond, float *work, int *info) {
  int nn = *n, lda_val = *lda;
  float anorm_val = *anorm;
  char norm_type = toupper(*norm);
  *info = 0;

  if (norm_type != '1' && norm_type != 'O' && norm_type != 'I') {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (lda_val < nn || lda_val < 1) {
    *info = -4;
    return;
  }
  if (anorm_val < 0.0f) {
    *info = -5;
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

  // Estimate ||inv(A)||_1 using simple diagonal-based approximation
  // Full implementation would use zlacn2 for better estimate
  float ainvnm = 0.0f;
  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * lda_val);
    float diag_abs = sqrtf(a[idx] * a[idx] + a[idx + 1] * a[idx + 1]);
    if (diag_abs > 0.0f) {
      ainvnm += 1.0f / diag_abs;
    } else {
      *rcond = 0.0f;
      return;
    }
  }
  ainvnm /= nn; // Average

  *rcond = (1.0f / anorm_val) / ainvnm;
  if (*rcond > 1.0f)
    *rcond = 1.0f;
}


