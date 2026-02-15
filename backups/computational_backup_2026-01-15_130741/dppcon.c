#include <math.h>

/* Rough rcond estimate for SPD packed factor */
LAPACK_KERNEL void dppcon_(const char *uplo, const int *n, const double *ap,
             const double *anorm, double *rcond, double *work, int *iwork,
             int *info) {
  (void)work;
  (void)iwork;
  int nn = *n;
  int upper = (uplo && (uplo[0] == 'U' || uplo[0] == 'u'));
  *info = 0;
  *rcond = 0.0;

  if (!uplo || (!upper && !(uplo[0] == 'L' || uplo[0] == 'l'))) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (*anorm < 0.0) {
    *info = -4;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0;
    return;
  }
  if (*anorm == 0.0)
    return;

  double mind = INFINITY;
  if (upper) {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      double d = ap[idx + j];
      if (d < mind)
        mind = d;
      idx += j + 1;
    }
  } else {
    int idx = 0;
    for (int j = 0; j < nn; j++) {
      double d = ap[idx];
      if (d < mind)
        mind = d;
      idx += nn - j;
    }
  }
  if (!isfinite(mind) || mind <= 0.0)
    return;
  double est = (mind * mind) / *anorm;
  if (est > 1.0)
    est = 1.0;
  *rcond = est;
}

