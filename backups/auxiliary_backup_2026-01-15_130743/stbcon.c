/* stbcon - Banded triangular condition number */
#include <math.h>
LAPACK_AUX void stbcon_(char *norm, char *uplo, char *diag, int *n, int *kd,
                           float *ab, int *ldab, float *rcond, float *work,
                           int *iwork, int *info) {
  int nn = *n, kdd = *kd, ldabb = *ldab;
  char nm = *norm, up = *uplo, di = *diag;
  *info = 0;
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (kdd < 0) {
    *info = -5;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  // Compute ||A|| from band storage
  float anorm = 0.0f;

  if (nm == '1') {
    // 1-norm (max column sum)
    for (int j = 0; j < nn; j++) {
      float sum = 0.0f;
      int k_start = (up == 'U') ? ((kdd > j) ? kdd - j : 0) : 0;
      int k_end = (up == 'U') ? kdd : ((j + kdd < nn - 1) ? kdd : nn - j - 1);
      for (int k = k_start; k <= k_end; k++) {
        sum += fabsf(ab[k + j * ldabb]);
      }
      if (sum > anorm)
        anorm = sum;
    }
  } else {
    // Inf-norm (max row sum)
    float *rowsums = work;
    for (int i = 0; i < nn; i++)
      rowsums[i] = 0.0f;

    for (int j = 0; j < nn; j++) {
      int k_start = (up == 'U') ? ((kdd > j) ? kdd - j : 0) : 0;
      int k_end = (up == 'U') ? kdd : ((j + kdd < nn - 1) ? kdd : nn - j - 1);
      for (int k = k_start; k <= k_end; k++) {
        int i = (up == 'U') ? (j - kdd + k) : (j + k);
        if (i >= 0 && i < nn) {
          rowsums[i] += fabsf(ab[k + j * ldabb]);
        }
      }
    }

    for (int i = 0; i < nn; i++) {
      if (rowsums[i] > anorm)
        anorm = rowsums[i];
    }
  }

  if (anorm <= 0.0f) {
    *rcond = 0.0f;
    return;
  }

  // Estimate ||inv(A)||_1 using diagonal
  float ainvnorm = 0.0f;
  for (int i = 0; i < nn; i++) {
    int k_diag = (up == 'U') ? kdd : 0;
    float aii = (di == 'U') ? 1.0f : fabsf(ab[k_diag + i * ldabb]);
    if (aii > 0.0f)
      ainvnorm += 1.0f / aii;
  }

  *rcond = (ainvnorm > 0.0f) ? (1.0f / (anorm * ainvnorm)) : 0.0f;
}


