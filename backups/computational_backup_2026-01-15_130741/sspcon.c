/* sspcon - Estimate rcond of packed symmetric matrix from factorization (single
 * precision) */
#include <math.h>
LAPACK_KERNEL void sspcon_(const char *uplo, const int *n, const float *ap, const int *ipiv,
             const float *anorm, float *rcond, float *work, int *iwork,
             int *info) {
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
      float d = fabsf(ap[j * (j + 1) / 2 + j]);
      if (d < mind)
        mind = d;
    }
  } else {
    for (int i = 0; i < nn; i++) {
      float d = fabsf(ap[i * (2 * nn - i + 1) / 2 + i]);
      if (d < mind)
        mind = d;
    }
  }

  if (!isfinite(mind) || mind <= 0.0f)
    return;

  float est = mind / (*anorm);
  if (est > 1.0f)
    est = 1.0f;
  *rcond = est;
}

