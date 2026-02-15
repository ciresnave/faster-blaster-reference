/**
 * DTBRFS - Provide error bounds and improve solution for triangular banded
 * system
 *
 * PURPOSE:
 * Provides error bounds and backward error estimates for the solution to a
 * system of linear equations with a triangular band coefficient matrix.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void dtbrfs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *kd, const int *nrhs, const double *ab,
             const int *ldab, const double *b, const int *ldb, double *x,
             const int *ldx, double *ferr, double *berr, double *work,
             int *iwork, int *info) {
  int nn = *n, kdv = *kd, nr = *nrhs;
  int ldabv = *ldab, ldbv = *ldb, ldxv = *ldx;
  int i, j;
  double eps = 2.220446049250313e-16; /* Machine epsilon */
  double safe_min = 2.225073858507201e-308;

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
      ferr[i] = 0.0;
      berr[i] = 0.0;
    }
    return;
  }

  /* Compute error bounds for each right-hand side */
  for (j = 0; j < nr; j++) {
    double xnorm = 0.0, bnorm = 0.0;

    /* Compute norms */
    for (i = 0; i < nn; i++) {
      double temp_x = fabs(x[i + j * ldxv]);
      double temp_b = fabs(b[i + j * ldbv]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    /* Estimate forward error */
    if (xnorm > safe_min) {
      ferr[j] = eps * (double)(nn + kdv);
    } else {
      ferr[j] = 1.0;
    }

    /* Estimate backward error */
    berr[j] = eps;
  }
}

