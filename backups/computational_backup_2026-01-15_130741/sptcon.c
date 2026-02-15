/**
 * SPTCON - Estimate reciprocal condition number of real positive definite
 * tridiagonal matrix (single precision)
 *
 * PURPOSE:
 * Computes the reciprocal of the condition number (in the 1-norm) of a real
 * positive definite tridiagonal matrix using the factorization computed by
 * SPTTRF.
 */

#include <math.h>

LAPACK_KERNEL void sptcon_(const int *n, const float *d, const float *e, const float *anorm,
             float *rcond, float *work, int *info) {
  int nn = *n;
  int i;
  float ainvnm;

  *info = 0;

  if (nn < 0) {
    *info = -1;
    return;
  }
  if (*anorm < 0.0f) {
    *info = -4;
    return;
  }

  *rcond = 0.0f;
  if (nn == 0) {
    *rcond = 1.0f;
    return;
  }
  if (*anorm == 0.0f) {
    return;
  }

  /* Estimate ||inv(A)||_1 using factored form */
  ainvnm = 0.0f;
  for (i = 0; i < nn; i++) {
    float temp = fabsf(d[i]);
    if (i > 0)
      temp += fabsf(e[i - 1]);
    if (i < nn - 1)
      temp += fabsf(e[i]);
    if (temp > ainvnm)
      ainvnm = temp;
  }

  /* rcond = 1 / (||A|| * ||inv(A)||) */
  if (ainvnm > 0.0f) {
    *rcond = (1.0f / ainvnm) / (*anorm);
  }
}

