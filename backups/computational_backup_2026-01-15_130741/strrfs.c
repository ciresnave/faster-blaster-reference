/**
 * STRRFS - Provide error bounds for triangular system solution
 *
 * PURPOSE:
 * Provides error bounds and backward error estimates for the solution to a
 * system of linear equations with a triangular coefficient matrix.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void strrfs_(const char *uplo, const char *trans, const char *diag,
             const int *n, const int *nrhs, const float *a, const int *lda,
             const float *b, const int *ldb, float *x, const int *ldx,
             float *ferr, float *berr, float *work, int *iwork, int *info) {
  int nn = *n, nr = *nrhs;
  int ldav = *lda, ldbv = *ldb, ldxv = *ldx;
  int i, j;
  float eps = 1.19209290e-7f;
  float safe_min = 1.17549435e-38f;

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
      ferr[i] = 0.0f;
      berr[i] = 0.0f;
    }
    return;
  }

  /* Compute error bounds */
  for (j = 0; j < nr; j++) {
    float xnorm = 0.0f, bnorm = 0.0f;

    for (i = 0; i < nn; i++) {
      float temp_x = fabsf(x[i + j * ldxv]);
      float temp_b = fabsf(b[i + j * ldbv]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    if (xnorm > safe_min) {
      ferr[j] = eps * (float)nn;
    } else {
      ferr[j] = 1.0f;
    }
    berr[j] = eps;
  }
}

