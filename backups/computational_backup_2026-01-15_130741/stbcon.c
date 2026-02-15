#include <math.h>

/* Rough rcond estimate for triangular band matrix */
LAPACK_KERNEL void stbcon_(const char *norm, const char *uplo, const char *diag, const int *n,
             const int *kd, const float *ab, const int *ldab, float *rcond,
             float *work, int *iwork, int *info) {
  (void)work;
  (void)iwork;
  int nn = *n, kdv = *kd, ld = *ldab;
  int upper = (uplo && (uplo[0] == 'U' || uplo[0] == 'u'));
  int unitd = (diag && (diag[0] == 'U' || diag[0] == 'u'));
  *info = 0;
  *rcond = 0.0f;

  if (!norm || !(norm[0] == '1' || norm[0] == 'O' || norm[0] == 'o' ||
                 norm[0] == 'I' || norm[0] == 'i')) {
    *info = -1;
    return;
  }
  if (!uplo || (!upper && !(uplo[0] == 'L' || uplo[0] == 'l'))) {
    *info = -2;
    return;
  }
  if (!diag || (!unitd && !(diag[0] == 'N' || diag[0] == 'n'))) {
    *info = -3;
    return;
  }
  if (nn < 0) {
    *info = -4;
    return;
  }
  if (kdv < 0) {
    *info = -5;
    return;
  }
  if (ld < kdv + 1) {
    *info = -7;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  float anorm = 0.0f;
  for (int j = 0; j < nn; j++) {
    float colsum = 0.0f;
    if (upper) {
      int i_start = j - kdv;
      if (i_start < 0)
        i_start = 0;
      for (int i = i_start; i <= j; i++) {
        int row = kdv + i - j;
        float val = (unitd && i == j) ? 1.0f : fabsf(ab[row + j * ld]);
        colsum += val;
      }
    } else {
      int i_end = j + kdv;
      if (i_end > nn - 1)
        i_end = nn - 1;
      for (int i = j; i <= i_end; i++) {
        int row = i - j;
        float val = (unitd && i == j) ? 1.0f : fabsf(ab[row + j * ld]);
        colsum += val;
      }
    }
    if (colsum > anorm)
      anorm = colsum;
  }

  if (anorm == 0.0f)
    return;

  float mind = unitd ? 1.0f : INFINITY;
  if (!unitd) {
    if (upper) {
      for (int j = 0; j < nn; j++) {
        float d = fabsf(ab[kdv + j * ld]);
        if (d < mind)
          mind = d;
      }
    } else {
      for (int j = 0; j < nn; j++) {
        float d = fabsf(ab[j * ld]);
        if (d < mind)
          mind = d;
      }
    }
  }

  if (!isfinite(mind) || mind <= 0.0f)
    return;
  float est = mind / anorm;
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}

