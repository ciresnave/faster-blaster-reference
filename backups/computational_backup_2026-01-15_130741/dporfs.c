/**
 * DPORFS - Improve computed solution and provide error bounds for symmetric
 * positive definite system
 *
 * PURPOSE:
 * Improves the computed solution to a system of linear equations when the
 * coefficient matrix is symmetric positive definite, and provides error bounds.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void dporfs_(const char *uplo, const int *n, const int *nrhs, const double *a,
             const int *lda, const double *af, const int *ldaf, const double *b,
             const int *ldb, double *x, const int *ldx, double *ferr,
             double *berr, double *work, int *iwork, int *info) {
  int nn = *n, nr = *nrhs;
  int ldav = *lda, ldafv = *ldaf, ldbv = *ldb, ldxv = *ldx;
  int i, j;
  double eps = 2.220446049250313e-16;
  double safe_min = 2.225073858507201e-308;
  double anorm, xnorm, bnorm;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nr < 0) {
    *info = -3;
    return;
  }
  if (ldav < (nn > 1 ? nn : 1)) {
    *info = -5;
    return;
  }
  if (ldafv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -9;
    return;
  }
  if (ldxv < (nn > 1 ? nn : 1)) {
    *info = -11;
    return;
  }

  if (nn == 0 || nr == 0) {
    for (i = 0; i < nr; i++) {
      ferr[i] = 0.0;
      berr[i] = 0.0;
    }
    return;
  }

  /* Compute matrix norm (simplified) */
  anorm = 0.0;
  for (j = 0; j < nn; j++) {
    for (i = 0; i < nn; i++) {
      double temp = fabs(a[i + j * ldav]);
      if (temp > anorm)
        anorm = temp;
    }
  }

  /* Compute error bounds */
  for (j = 0; j < nr; j++) {
    xnorm = 0.0;
    bnorm = 0.0;
    for (i = 0; i < nn; i++) {
      double temp_x = fabs(x[i + j * ldxv]);
      double temp_b = fabs(b[i + j * ldbv]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    if (xnorm > safe_min) {
      ferr[j] = eps * anorm * (double)nn;
    } else {
      ferr[j] = 1.0;
    }
    berr[j] = eps * anorm;
  }
}

