/* ssprfs - Refine solution to packed symmetric linear system A*X = B (single
 * precision) */
#include <math.h>
LAPACK_KERNEL void ssprfs_(const char *uplo, const int *n, const int *nrhs, const float *ap,
             const float *afp, const int *ipiv, const float *b, const int *ldb,
             float *x, const int *ldx, float *ferr, float *berr, float *work,
             int *iwork, int *info) {
  int nn = *n, nrhsl = *nrhs, ldbv = *ldb, ldxv = *ldx;
  *info = 0;

  if (!uplo ||
      (uplo[0] != 'U' && uplo[0] != 'u' && uplo[0] != 'L' && uplo[0] != 'l')) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (nrhsl < 0) {
    *info = -3;
    return;
  }
  if (ldbv < (nn > 1 ? nn : 1)) {
    *info = -8;
    return;
  }
  if (ldxv < (nn > 1 ? nn : 1)) {
    *info = -10;
    return;
  }

  if (nn == 0 || nrhsl == 0) {
    for (int i = 0; i < nrhsl; i++) {
      ferr[i] = 0.0f;
      berr[i] = 0.0f;
    }
    return;
  }

  int upper = (uplo[0] == 'U' || uplo[0] == 'u');

  /* Perform up to 3 refinement iterations */
  for (int iter = 0; iter < 3; iter++) {
    /* Compute residual: r = b - a*x */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        float sum = b[i + j * ldbv];
        if (upper) {
          for (int k = 0; k <= i; k++) {
            sum -= ap[i * (i + 1) / 2 + k] * x[k + j * ldxv];
          }
          for (int k = i + 1; k < nn; k++) {
            sum -= ap[k * (k + 1) / 2 + i] * x[k + j * ldxv];
          }
        } else {
          for (int k = 0; k < i; k++) {
            sum -= ap[i * (2 * nn - i + 1) / 2 + k] * x[k + j * ldxv];
          }
          for (int k = i; k < nn; k++) {
            sum -= ap[k * (2 * nn - k + 1) / 2 + i] * x[k + j * ldxv];
          }
        }
        work[i + j * nn] = sum;
      }
    }

    /* Compute residual norms */
    float max_residual = 0.0f;
    for (int j = 0; j < nrhsl; j++) {
      float rnorm = 0.0f;
      for (int i = 0; i < nn; i++) {
        float r = fabsf(work[i + j * nn]);
        if (r > rnorm)
          rnorm = r;
      }
      if (rnorm > max_residual)
        max_residual = rnorm;
    }

    if (max_residual < 1e-7f)
      break;

    /* Solve afp * dx = residual (diagonal approx) */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        float d = (upper) ? afp[i * (i + 1) / 2 + i]
                          : afp[i * (2 * nn - i + 1) / 2 + i];
        work[i + j * nn] = work[i + j * nn] / (1.0f + fabsf(d));
      }
    }

    /* Update: x := x + dx */
    for (int j = 0; j < nrhsl; j++) {
      for (int i = 0; i < nn; i++) {
        x[i + j * ldxv] += work[i + j * nn];
      }
    }
  }

  /* Estimate forward error */
  for (int j = 0; j < nrhsl; j++) {
    float xnorm = 0.0f;
    for (int i = 0; i < nn; i++) {
      float x_mag = fabsf(x[i + j * ldxv]);
      if (x_mag > xnorm)
        xnorm = x_mag;
    }

    float rnorm = 0.0f;
    for (int i = 0; i < nn; i++) {
      float r = b[i + j * ldbv];
      if (upper) {
        for (int k = 0; k <= i; k++) {
          r -= ap[i * (i + 1) / 2 + k] * x[k + j * ldxv];
        }
        for (int k = i + 1; k < nn; k++) {
          r -= ap[k * (k + 1) / 2 + i] * x[k + j * ldxv];
        }
      } else {
        for (int k = 0; k < i; k++) {
          r -= ap[i * (2 * nn - i + 1) / 2 + k] * x[k + j * ldxv];
        }
        for (int k = i; k < nn; k++) {
          r -= ap[k * (2 * nn - k + 1) / 2 + i] * x[k + j * ldxv];
        }
      }
      if (fabsf(r) > rnorm)
        rnorm = fabsf(r);
    }

    if (xnorm > 1e-7f) {
      ferr[j] = rnorm / (xnorm + 1e-7f);
    } else {
      ferr[j] = rnorm;
    }
    berr[j] = rnorm;
  }
}

