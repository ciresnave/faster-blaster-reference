#include <math.h>

/* Rough rcond estimate for SPD band matrix from its Cholesky factor */
LAPACK_KERNEL void dpbcon_(const char *uplo, const int *n, const int *kd, const double *ab,
             const int *ldab, const double *anorm, double *rcond, double *work,
             int *iwork, int *info) {
  (void)work;
  (void)iwork;
  int nn = *n, kdv = *kd, ld = *ldab;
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
  if (kdv < 0) {
    *info = -3;
    return;
  }
  if (ld < kdv + 1) {
    *info = -5;
    return;
  }
  if (*anorm < 0.0) {
    *info = -6;
    return;
  }
  if (nn == 0) {
    *rcond = 1.0;
    return;
  }
  if (*anorm == 0.0)
    return;

  double mind = INFINITY;
  for (int j = 0; j < nn; j++) {
    int diag_row = upper ? kdv : 0;
    double d = ab[diag_row + j * ld];
    if (d < mind)
      mind = d;
  }
  if (!isfinite(mind) || mind <= 0.0)
    return;
  double est = (mind * mind) / *anorm;
  if (est > 1.0)
    est = 1.0;
  *rcond = est;
}

