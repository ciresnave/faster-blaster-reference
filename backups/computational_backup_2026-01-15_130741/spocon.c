#include <math.h>

/* Rough rcond estimate for SPD matrix from Cholesky factor */
LAPACK_KERNEL void spocon_(const char *uplo, const int *n, const float *a, const int *lda,
             const float *anorm, float *rcond, float *work, int *iwork,
             int *info) {
  (void)work;
  (void)iwork;
  int nn = *n, ld = *lda;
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
  if (ld < (nn > 1 ? nn : 1)) {
    *info = -4;
    return;
  }
  if (*anorm < 0.0f) {
    *info = -5;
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
    for (int j = 0; j < nn; j++) {
      float d = a[j * ld + j];
      if (d < mind)
        mind = d;
    }
  } else {
    for (int j = 0; j < nn; j++) {
      float d = a[j + j * ld];
      if (d < mind)
        mind = d;
    }
  }

  if (!isfinite(mind) || mind <= 0.0f)
    return;
  float est = (mind * mind) / *anorm;
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}

