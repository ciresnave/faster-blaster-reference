/* ctbcon - Estimate reciprocal condition number of complex triangular band
 * matrix */
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void ctbcon_(char *norm, char *uplo, char *diag, int *n, int *kd,
                           float *ab, int *ldab, float *rcond, float *work,
                           int *info) {
  int nn = *n, kd_val = *kd, ldab_val = *ldab;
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
  if (kd_val < 0) {
    *info = -5;
    return;
  }
  if (ldab_val < kd_val + 1) {
    *info = -7;
    return;
  }

  *rcond = 0.0f;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  // Compute norm of band triangular matrix
  float anorm = 0.0f;
  if (diag_type == 'U') {
    anorm = (float)nn;
  } else {
    // Diagonal stored at ab[kd + j*ldab] for column j
    for (int j = 0; j < nn; j++) {
      int idx = 2 * (kd_val + j * ldab_val);
      float diag_abs = sqrtf(ab[idx] * ab[idx] + ab[idx + 1] * ab[idx + 1]);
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
    for (int j = 0; j < nn; j++) {
      int idx = 2 * (kd_val + j * ldab_val);
      float diag_abs = sqrtf(ab[idx] * ab[idx] + ab[idx + 1] * ab[idx + 1]);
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


