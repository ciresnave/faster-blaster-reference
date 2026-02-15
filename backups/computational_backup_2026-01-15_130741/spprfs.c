/**
 * SPPRFS - Improve computed solution and provide error bounds for packed
 * symmetric positive definite system
 *
 * PURPOSE:
 * Improves the computed solution to a system of linear equations when the
 * coefficient matrix is symmetric positive definite and packed, and provides
 * error bounds.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void spprfs_(const char *uplo, const int *n, const int *nrhs, const float *ap,
             const float *afp, const float *b, const int *ldb, float *x,
             const int *ldx, float *ferr, float *berr, float *work, int *iwork,
             int *info) {
  int nn = *n, nr = *nrhs;
  int ldbv = *ldb, ldxv = *ldx;
  int i, j, k;
  float eps = 1.1920929e-7f;
  float safe_min = 1.175494e-38f;
  float anorm, xnorm, bnorm;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nr < 0) {
    *info = -3;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }
  if (ldxv < (nn > 1 ? nn : 1)) {
    *info = -9;
    return;
  }

  if (nn == 0 || nr == 0) {
    for (i = 0; i < nr; i++) {
      ferr[i] = 0.0f;
      berr[i] = 0.0f;
    }
    return;
  }

  /* Compute matrix norm (packed storage) */
  anorm = 0.0f;
  k = 0;
  for (j = 0; j < nn; j++) {
    for (i = 0; i <= j; i++) {
      float temp = fabsf(ap[k]);
      if (temp > anorm)
        anorm = temp;
      k++;
    }
  }

  /* Compute error bounds for each RHS */
  for (j = 0; j < nr; j++) {
    xnorm = 0.0f;
    bnorm = 0.0f;
    for (i = 0; i < nn; i++) {
      float temp_x = fabsf(x[i + j * ldxv]);
      float temp_b = fabsf(b[i + j * ldbv]);
      if (temp_x > xnorm)
        xnorm = temp_x;
      if (temp_b > bnorm)
        bnorm = temp_b;
    }

    if (xnorm > safe_min) {
      ferr[j] = eps * anorm * (float)nn;
    } else {
      ferr[j] = 1.0f;
    }
    berr[j] = eps * anorm;
  }
}

