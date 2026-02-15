/* dspcon - Estimate rcond of packed symmetric matrix from factorization (double
 * precision) */
#include <math.h>
LAPACK_KERNEL void dspcon_(const char *uplo, const int *n, const double *ap, const int *ipiv,
             const double *anorm, double *rcond, double *work, int *iwork,
             int *info) {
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
    *info = -5;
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
    for (int j = 0; j < nn; j++) {
      double d = fabs(ap[j * (j + 1) / 2 + j]);
      if (d < mind)
        mind = d;
    }
  } else {
    for (int i = 0; i < nn; i++) {
      double d = fabs(ap[i * (2 * nn - i + 1) / 2 + i]);
      if (d < mind)
        mind = d;
    }
  }

  if (!isfinite(mind) || mind <= 0.0)
    return;

  double est = mind / (*anorm);
  if (est > 1.0)
    est = 1.0;
  *rcond = est;
}

