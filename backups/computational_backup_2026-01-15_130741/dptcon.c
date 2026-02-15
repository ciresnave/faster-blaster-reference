/**
 * DPTCON - Estimate reciprocal condition number of real positive definite
 * tridiagonal matrix
 *
 * PURPOSE:
 * Computes the reciprocal of the condition number (in the 1-norm) of a real
 * positive definite tridiagonal matrix using the factorization computed by
 * DPTTRF.
 */

#include <math.h>

LAPACK_KERNEL void dptcon_(const int *n, const double *d, const double *e,
             const double *anorm, double *rcond, double *work, int *info) {
  int nn = *n;
  int i;
  double ainvnm;

  *info = 0;

  if (nn < 0) {
    *info = -1;
    return;
  }
  if (*anorm < 0.0) {
    *info = -4;
    return;
  }

  *rcond = 0.0;
  if (nn == 0) {
    *rcond = 1.0;
    return;
  }
  if (*anorm == 0.0) {
    return;
  }

  /* Estimate ||inv(A)||_1 using factored form */
  ainvnm = 0.0;
  for (i = 0; i < nn; i++) {
    double temp = fabs(d[i]);
    if (i > 0)
      temp += fabs(e[i - 1]);
    if (i < nn - 1)
      temp += fabs(e[i]);
    if (temp > ainvnm)
      ainvnm = temp;
  }

  /* rcond = 1 / (||A|| * ||inv(A)||) */
  if (ainvnm > 0.0) {
    *rcond = (1.0 / ainvnm) / (*anorm);
  }
}

