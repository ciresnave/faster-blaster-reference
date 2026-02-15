#include <math.h>

/* Rough rcond estimate for triangular matrix */
LAPACK_KERNEL void strcon_(const char *norm, const char *uplo, const char *diag, const int *n,
             const float *a, const int *lda, float *rcond, float *work,
             int *iwork, int *info) {
  (void)work;
  (void)iwork;
  int nn = *n, ld = *lda;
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
  if (ld < (nn > 1 ? nn : 1)) {
    *info = -6;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }

  float anorm = 0.0f;
  if (norm[0] == 'I' || norm[0] == 'i') {
    /* infinity norm: row sums */
    for (int i = 0; i < nn; i++) {
      float rowsum = 0.0f;
      if (upper) {
        for (int j = i; j < nn; j++) {
          float val = (unitd && i == j) ? 1.0f : fabsf(a[i + j * ld]);
          rowsum += val;
        }
      } else {
        for (int j = 0; j <= i; j++) {
          float val = (unitd && i == j) ? 1.0f : fabsf(a[i + j * ld]);
          rowsum += val;
        }
      }
      if (rowsum > anorm)
        anorm = rowsum;
    }
  } else {
    /* 1-norm: column sums */
    for (int j = 0; j < nn; j++) {
      float colsum = 0.0f;
      if (upper) {
        for (int i = 0; i <= j; i++) {
          float val = (unitd && i == j) ? 1.0f : fabsf(a[i + j * ld]);
          colsum += val;
        }
      } else {
        for (int i = j; i < nn; i++) {
          float val = (unitd && i == j) ? 1.0f : fabsf(a[i + j * ld]);
          colsum += val;
        }
      }
      if (colsum > anorm)
        anorm = colsum;
    }
  }

  if (anorm == 0.0f)
    return;

  float mind = unitd ? 1.0f : INFINITY;
  if (!unitd) {
    for (int j = 0; j < nn; j++) {
      float d = fabsf(a[j * ld + j]);
      if (d < mind)
        mind = d;
    }
  }

  if (!isfinite(mind) || mind <= 0.0f)
    return;
  float est = mind / anorm;
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}

