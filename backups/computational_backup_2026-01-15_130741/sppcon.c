#include <math.h>

/* Rough rcond estimate for SPD packed factor */
LAPACK_KERNEL void sppcon_(const char *uplo, const int *n, const float *ap,
             const float *anorm, float *rcond, float *work, int *iwork,
             int *info) {
  (void)work;
  (void)iwork;
  int nn = *n;
  int upper = (uplo && (uplo[0] == 'U' || uplo[0] == 'u'));
  *info = 0;
  *rcond = 0.0f;

  if (!uplo || (!upper && !(uplo[0] == 'L' || uplo[0] == 'l'))) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (*anorm < 0.0f) {
    *info = -4;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }
  if (*anorm == 0.0f)
    return;

  float mind = INFINITY;
  if (upper) {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      float d = ap[idx + j];
      if (d < mind)
        mind = d;
      idx += j + 1;
    }
  } else {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      float d = ap[idx];
      if (d < mind)
        mind = d;
      idx += nn - j;
    }
  }
  if (!isfinite(mind) || mind <= 0.0f)
    return;
  float est = (mind * mind) / *anorm;
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}

