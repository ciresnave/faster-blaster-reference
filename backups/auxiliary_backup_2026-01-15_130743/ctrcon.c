/* ctrcon - Estimate reciprocal condition number of complex triangular matrix */
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void ctrcon_(char *norm, char *uplo, char *diag, int *n, float *a,
                           int *lda, float *rcond, float *work, int *info) {
  int nn = *n, lda_val = *lda;
  char norm_type = toupper(*norm);
  char uplo_type = toupper(*uplo);
  char diag_type = toupper(*diag);
  *info = 0;

  if (norm_type != '1' && norm_type != 'O' && norm_type != 'I') {
    *info = -1;
    return;
  }
  if (uplo_type != 'U' && uplo_type != 'L') {
    *info = -2;
    return;
  }
  if (diag_type != 'U' && diag_type != 'N') {
    *info = -3;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (lda_val < nn || lda_val < 1) {
    *info = -6;
    return;
  }

  *rcond = 0.0f;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  // Compute norm of triangular matrix
  float anorm = 0.0f;
  if (diag_type == 'U') {
    anorm = (float)nn;
  } else {
    for (int i = 0; i < nn; i++) {
      int idx = 2 * (i + i * lda_val);
      float diag_abs = sqrtf(a[idx] * a[idx] + a[idx + 1] * a[idx + 1]);
      if (diag_abs > anorm)
        anorm = diag_abs;
    }
  }

  if (anorm == 0.0f) {
    *rcond = 0.0f;
    return;
  }

  // Estimate ||inv(A)||_1
  float ainvnm = 0.0f;
  if (diag_type == 'U') {
    ainvnm = 1.0f;
  } else {
    for (int i = 0; i < nn; i++) {
      int idx = 2 * (i + i * lda_val);
      float diag_abs = sqrtf(a[idx] * a[idx] + a[idx + 1] * a[idx + 1]);
      if (diag_abs > 0.0f) {
        float inv_diag = 1.0f / diag_abs;
        if (inv_diag > ainvnm)
          ainvnm = inv_diag;
      } else {
        *rcond = 0.0f;
        return;
      }
    }
  }

  *rcond = (1.0f / anorm) / ainvnm;
  if (*rcond > 1.0f)
    *rcond = 1.0f;
}


