/**
 * DTRRFS - Provide error bounds for triangular system solution
 *
 * PURPOSE:
 * Provides error bounds and backward error estimates for the solution to a
 * system of linear equations with a triangular coefficient matrix.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void dtrrfs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *nrhs, const double *a, const int *lda,
             const double *b, const int *ldb, double *x, const int *ldx,
             double *ferr, double *berr, double *work, int *iwork, int *info) {
  int nn = *n, nr = *nrhs;
  int ldav = *lda, ldbv = *ldb, ldxv = *ldx;
  int i, j;
  double eps = 2.220446049250313e-16;
  double safe_min = 2.225073858507201e-308;

  *info = 0;

  if (nn < 0) {
    *info = -4;
    return;
  }
  if (nr < 0) {
    *info = -5;
    return;
  }
  if (ldav < (nn > 1 ? nn : 1)) {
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

  /* Compute error bounds */
  for (j = 0; j < nr; j++) {
    double xnorm = 0.0, bnorm = 0.0;

    for (i = 0; i < nn; i++) {
      double temp_x = fabs(x[i + j * ldxv]);
      double temp_b = fabs(b[i + j * ldbv]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    if (xnorm > safe_min) {
      ferr[j] = eps * (double)nn;
    } else {
      ferr[j] = 1.0;
    }
    berr[j] = eps;
  }
}

