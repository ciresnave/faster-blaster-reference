/* dptcon - Estimate condition number of positive definite tridiagonal matrix */
#include <ctype.h>
#include <math.h>

LAPACK_AUX void dptcon_(char *uplo, int *n, double *d, double *e,
                           double *anorm, double *rcond, double *work,
                           int *info) {
  if (*n < 0) {
    *info = -2;
    return;
  }
  if (!d || !e || !anorm || !rcond) {
    *info = -1;
    return;
  }

  *info = 0;
  int nn = *n;
  double anormm = *anorm;

  if (nn == 0) {
    *rcond = 1.0;
    return;
  }

  if (anormm <= 0.0) {
    *rcond = 0.0;
    return;
  }

  // Estimate ||inv(A)||_1 for tridiagonal matrix
  // A is stored with diagonal in d and off-diagonal in e
  double ainvnorm = 0.0;

  // For positive definite tridiagonal, use diagonal-based estimate
  for (int i = 0; i < nn; i++) {
    if (d[i] > 0.0) {
      ainvnorm += 1.0 / d[i];
    } else {
      *rcond = 0.0;
      return;
    }
  }

  // Add contribution from off-diagonal
  for (int i = 0; i < nn - 1; i++) {
    if (d[i] > 0.0 && d[i + 1] > 0.0) {
      ainvnorm += fabs(e[i]) / (d[i] * d[i + 1]);
    }
  }

  *rcond = 1.0 / (anormm * ainvnorm);
}


