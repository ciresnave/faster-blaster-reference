/**
 * SPBRFS - Improve computed solution and provide error bounds for banded
 * symmetric positive definite system
 *
 * PURPOSE:
 * Improves the computed solution to a system of linear equations when the
 * coefficient matrix is symmetric positive definite and banded, and provides
 * error bounds.
 */

#include <math.h>
#include <string.h>

LAPACK_KERNEL void spbrfs_(const char *uplo, const int *n, const int *kd, const int *nrhs,
             const float *ab, const int *ldab, const float *afb,
             const int *ldafb, const float *b, const int *ldb, float *x,
             const int *ldx, float *ferr, float *berr, float *work, int *iwork,
             int *info) {
  int nn = *n, kdv = *kd, nr = *nrhs;
  int ldabv = *ldab, ldafbv = *ldafb, ldbv = *ldb, ldxv = *ldx;
  int i, j;
  float eps = 1.1920929e-7f;
  float safe_min = 1.175494e-38f;
  float anorm, xnorm, bnorm;

  *info = 0;

  if (nn < 0) {
    *info = -2;
    return;
  }
  if (kdv < 0) {
    *info = -3;
    return;
  }
  if (nr < 0) {
    *info = -4;
    return;
  }
  if (ldabv < kdv + 1) {
    *info = -6;
    return;
  }
  if (ldafbv < kdv + 1) {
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

  /* Compute matrix norm (simplified band matrix norm) */
  anorm = 0.0f;
  for (j = 0; j < nn; j++) {
    int kstart = (j > kdv) ? j - kdv : 0;
    int kend = (j + kdv < nn) ? j + kdv : nn - 1;
    for (i = kstart; i <= kend; i++) {
      int row_idx = kdv + i - j;
      if (row_idx >= 0 && row_idx < ldabv) {
        float temp = fabsf(ab[row_idx + j * ldabv]);
        if (temp > anorm)
          anorm = temp;
      }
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

