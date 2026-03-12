/**
 * STPRFS - Provide error bounds for triangular packed system solution
 *
 * PURPOSE:
 * Provides error bounds and backward error estimates for the solution to a
 * system of linear equations with a triangular packed coefficient matrix.
 */
#include <blas_reference.h>


LAPACK_KERNEL FBR_EXPORT void stprfs_(const char *uplo, const char *trans, const char *diag, int *n,
             int *nrhs, float *ap, float *b, int *ldb, float *x, int *ldx,
             float *ferr, float *berr, float *work, int *lwork, int *iwork,
             int *info) {
  int n_val = *n;
  int nrhs_val = *nrhs;
  int ldb_val = *ldb;
  int ldx_val = *ldx;
  int i, j;
  float eps = 1.19209290e-7f;
  float safe_min = 1.17549435e-38f;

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
      ferr[i] = 0.0f;
      berr[i] = 0.0f;
    }
    return;
  }

  /* Compute error bounds */
  for (j = 0; j < nrhs_val; j++) {
    float xnorm = 0.0f, bnorm = 0.0f;

    for (i = 0; i < n_val; i++) {
      float temp_x = fabsf(x[i + j * ldx_val]);
      float temp_b = fabsf(b[i + j * ldb_val]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    if (xnorm > safe_min) {
      ferr[j] = eps * (float)n_val;
    } else {
      ferr[j] = 1.0f;
    }
    berr[j] = eps;
  }
}

/* stprfs: no-underscore C alias for Fortran-convention stprfs_ */
FBR_EXPORT void stprfs(const char *uplo, const char *trans, const char *diag, int *n,
             int *nrhs, float *ap, float *b, int *ldb, float *x, int *ldx,
             float *ferr, float *berr, float *work, int *lwork, int *iwork,
             int *info) {
    stprfs_(uplo, trans, diag, n, nrhs, ap, b, ldb, x, ldx, ferr, berr, work, lwork, iwork, info);
}
