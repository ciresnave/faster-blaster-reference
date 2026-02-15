#include <math.h>

/* Rough condition estimator for triangular packed matrix */
LAPACK_KERNEL void stpcon_(const char *norm, const char *uplo, const char *diag, const int *n,
             const float *ap, float *rcond, float *work, int *iwork,
             int *info) {
  (void)work;
  (void)iwork;
  int nn = *n;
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
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  /* Compute a crude 1-norm (or inf-norm) and minimal diagonal */
  float anorm = 0.0f;
  float mind = unitd ? 1.0f : INFINITY;

  if (upper) {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      float colsum = unitd ? 1.0f : 0.0f;
      for (int i = 0; i <= j; i++) {
        float aij = ap[idx + i];
        if (unitd && i == j) {
          continue;
        }
        colsum += fabsf(aij);
      }
      if (!unitd) {
        float dj = fabsf(ap[idx + j]);
        if (dj < mind)
          mind = dj;
      }
      if (colsum > anorm)
        anorm = colsum;
      idx += j + 1;
    }
  } else {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      float colsum = unitd ? 1.0f : fabsf(ap[idx]);
      if (!unitd) {
        float dj = fabsf(ap[idx]);
        if (dj < mind)
          mind = dj;
      }
      for (int i = 1; i < nn - j; i++) {
        colsum += fabsf(ap[idx + i]);
      }
      if (colsum > anorm)
        anorm = colsum;
      idx += nn - j;
    }
  }

  if (anorm == 0.0f)
    return;
  if (unitd)
    mind = 1.0f;
  if (!isfinite(mind) || mind <= 0.0f)
    return;

  float est = mind / anorm;
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}

