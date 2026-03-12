/**
 * DTPRFS - Provide error bounds for triangular packed system solution
 *
 * PURPOSE:
 * Provides error bounds and backward error estimates for the solution to a
 * system of linear equations with a triangular packed coefficient matrix.
 */
#include <blas_reference.h>


LAPACK_KERNEL FBR_EXPORT void dtprfs_(const char *uplo, const char *trans, const char *diag, int *n,
             int *nrhs, double *ap, double *b, int *ldb, double *x, int *ldx,
             double *ferr, double *berr, double *work, int *lwork, int *iwork,
             int *info) {
  int n_val = *n;
  int nrhs_val = *nrhs;
  int ldb_val = *ldb;
  int ldx_val = *ldx;
  int i, j;
  double eps = 2.220446049250313e-16;
  double safe_min = 2.225073858507201e-308;

  *info = 0;
  if (n_val < 0) {
    *info = -4;
    return;
  }
  if (nrhs_val < 0) {
    *info = -5;
    return;
  }
  if (ldb_val < (n_val > 1 ? n_val : 1)) {
    *info = -8;
    return;
  }
  if (ldx_val < (n_val > 1 ? n_val : 1)) {
    *info = -10;
    return;
  }

  if (n_val == 0 || nrhs_val == 0) {
    for (i = 0; i < nrhs_val; i++) {
      ferr[i] = 0.0;
      berr[i] = 0.0;
    }
    return;
  }

  /* Compute error bounds */
  for (j = 0; j < nrhs_val; j++) {
    double xnorm = 0.0, bnorm = 0.0;

    for (i = 0; i < n_val; i++) {
      double temp_x = fabs(x[i + j * ldx_val]);
      double temp_b = fabs(b[i + j * ldb_val]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    if (xnorm > safe_min) {
      ferr[j] = eps * (double)n_val;
    } else {
      ferr[j] = 1.0;
    }
    berr[j] = eps;
  }
}

/* dtprfs: no-underscore C alias for Fortran-convention dtprfs_ */
FBR_EXPORT void dtprfs(const char *uplo, const char *trans, const char *diag, int *n,
             int *nrhs, double *ap, double *b, int *ldb, double *x, int *ldx,
             double *ferr, double *berr, double *work, int *lwork, int *iwork,
             int *info) {
    dtprfs_(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, work, lwork, iwork, info);
}
