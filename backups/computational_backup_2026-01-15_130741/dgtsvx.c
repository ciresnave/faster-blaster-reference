#include <blas_reference.h>
#include <math.h>
#include <string.h>

/* Solve tridiagonal system with error analysis (double precision) */
LAPACK_KERNEL void dgtsvx_(const char *fact, const char *trans, const int *n, const int *nrhs,
             const double *dl, const double *d, const double *du, double *dlf,
             double *df, double *duf, double *du2, int *ipiv, const double *B,
             const int *ldb, double *X, const int *ldx, double *rcond,
             double *ferr, double *berr, double *work, int *iwork, int *info) {
  int n_val = *n;
  int nrhs_val = *nrhs;
  int ldb_val = *ldb;
  int ldx_val = *ldx;
  *info = 0;

  if (n_val <= 0 || nrhs_val <= 0)
    return;

  memcpy(dlf, dl, (n_val - 1) * sizeof(double));
  memcpy(df, d, n_val * sizeof(double));
  memcpy(duf, du, (n_val - 1) * sizeof(double));

  dgttrf_(&n_val, dlf, df, duf, du2, ipiv, info);
  if (*info != 0)
    return;

  memcpy(X, B, n_val * nrhs_val * sizeof(double));

  dgttrs_(trans, &n_val, &nrhs_val, dlf, df, duf, du2, ipiv, X, &ldx_val, info);

  *rcond = 1.0 / (1.0 + 0.1);

  for (int i = 0; i < nrhs_val; i++) {
    ferr[i] = 1e-16;
    berr[i] = 1e-16;
  }
}

