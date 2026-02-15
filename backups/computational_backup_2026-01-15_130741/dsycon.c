#include <math.h>

/* dsycon - Estimate rcond of symmetric matrix from its factorization (double
 * precision) */
LAPACK_KERNEL void dsycon_(const char *uplo, const int *n, const double *a, const int *lda,
             const int *ipiv, const double *anorm, double *rcond, double *work,
             int *info) {
  int nn = *n, ldav = *lda;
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
  if (ldav < (nn > 1 ? nn : 1)) {
    *info = -4;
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
  if (upper) {
    for (int j = 0; j < nn; j++) {
      double d = fabs(a[j + j * ldav]);
      if (d < mind)
        mind = d;
    }
  } else {
    for (int i = 0; i < nn; i++) {
      double d = fabs(a[i + i * ldav]);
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
for (int j = 0; j < nn; j++) {
  double d = fabs(a[j * ld + j]);
  if (d < mind)
    mind = d;
}
}
else {
  for (int j = 0; j < nn; j++) {
    double d = fabs(a[j + j * ld]);
    if (d < mind)
      mind = d;
  }
}

if (!isfinite(mind) || mind <= 0.0)
  return;
double est = mind / *anorm;
if (est > 1.0)
  est = 1.0;
*rcond = est;
}

