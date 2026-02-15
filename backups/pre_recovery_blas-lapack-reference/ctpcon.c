/* ctpcon - Estimate reciprocal condition number of complex triangular packed
 * matrix */
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void ctpcon_(char *norm, char *uplo, char *diag, int *n,
                           float *ap, float *rcond, float *work, int *info) {
  int nn = *n;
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

  *rcond = 0.0f;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  // Compute triangle norm
  float anorm = 0.0f;
  if (diag_type == 'U') {
    anorm = (float)nn; // Unit diagonal
  } else {
    for (int k = 0; k < nn; k++) {
      int diag_idx = 2 * (k * (k + 1) / 2 + k);
      float diag_abs = sqrtf(ap[diag_idx] * ap[diag_idx] +
                             ap[diag_idx + 1] * ap[diag_idx + 1]);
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
    for (int k = 0; k < nn; k++) {
      int diag_idx = 2 * (k * (k + 1) / 2 + k);
      float diag_abs = sqrtf(ap[diag_idx] * ap[diag_idx] +
                             ap[diag_idx + 1] * ap[diag_idx + 1]);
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


