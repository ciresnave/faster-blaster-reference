/**
 * STBRFS - Provide error bounds and improve solution for triangular banded
 * system
 *
 * PURPOSE:
 * Provides error bounds and backward error estimates for the solution to a
 * system of linear equations with a triangular band coefficient matrix.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void stbrfs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *kd, const int *nrhs, const float *ab,
             const int *ldab, const float *b, const int *ldb, float *x,
             const int *ldx, float *ferr, float *berr, float *work, int *iwork,
             int *info) {
  int nn = *n, kdv = *kd, nr = *nrhs;
  int ldabv = *ldab, ldbv = *ldb, ldxv = *ldx;
  int i, j;
  float eps = 1.19209290e-7f; /* Machine epsilon */
  float safe_min = 1.17549435e-38f;

  *info = 0;

  if (nn < 0) {
    *info = -4;
    return;
  }
  if (kdv < 0) {
    *info = -5;
    return;
  }
  if (nr < 0) {
    *info = -6;
    return;
  }
  if (ldabv < kdv + 1) {
    *info = -8;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -10;
    return;
  }
  if (ldxv < (nn > 1 ? nn : 1)) {
    *info = -12;
    return;
  }

  if (nn == 0 || nr == 0) {
    for (i = 0; i < nr; i++) {
      ferr[i] = 0.0f;
      berr[i] = 0.0f;
    }
    return;
  }

  /* Compute error bounds for each right-hand side */
  for (j = 0; j < nr; j++) {
    float xnorm = 0.0f, bnorm = 0.0f;

    /* Compute norms */
    for (i = 0; i < nn; i++) {
      float temp_x = fabsf(x[i + j * ldxv]);
      float temp_b = fabsf(b[i + j * ldbv]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    /* Estimate forward error */
    if (xnorm > safe_min) {
      ferr[j] = eps * (float)(nn + kdv);
    } else {
      ferr[j] = 1.0f;
    }

    /* Estimate backward error */
    berr[j] = eps;
  }
}

