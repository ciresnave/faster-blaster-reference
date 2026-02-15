/* stpcon - Packed triangular condition number */
#include <math.h>
LAPACK_AUX void stpcon_(char *norm, char *uplo, char *diag, int *n,
                           float *ap, float *rcond, float *work, int *iwork,
                           int *info) {
  int nn = *n;
  char nm = *norm, up = *uplo, di = *diag;
  *info = 0;
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  // Compute ||A|| from packed storage
  float anorm = 0.0f;

  if (nm == '1') {
    // 1-norm (max column sum)
    for (int j = 0; j < nn; j++) {
      float sum = 0.0f;
      if (up == 'U') {
        for (int i = 0; i <= j; i++) {
          int idx = i + j * (j + 1) / 2;
          sum += fabsf(ap[idx]);
        }
      } else {
        for (int i = j; i < nn; i++) {
          int idx = i + (2 * nn - j - 1) * j / 2;
          sum += fabsf(ap[idx]);
        }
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
      if (up == 'U') {
        for (int i = 0; i <= j; i++) {
          int idx = i + j * (j + 1) / 2;
          rowsums[i] += fabsf(ap[idx]);
        }
      } else {
        for (int i = j; i < nn; i++) {
          int idx = i + (2 * nn - j - 1) * j / 2;
          rowsums[i] += fabsf(ap[idx]);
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
    int idx =
        (up == 'U') ? (i + i * (i + 1) / 2) : (i + (2 * nn - i - 1) * i / 2);
    float aii = (di == 'U') ? 1.0f : fabsf(ap[idx]);
    if (aii > 0.0f)
      ainvnorm += 1.0f / aii;
  }

  *rcond = (ainvnorm > 0.0f) ? (1.0f / (anorm * ainvnorm)) : 0.0f;
}


