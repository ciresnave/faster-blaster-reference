#include <math.h>

/* dgeqrf - QR factorization using Householder reflections (double precision) */
LAPACK_KERNEL void dgeqrf_(const int *m, const int *n, double *a, const int *lda, double *tau,
             double *work, const int *lwork, int *info) {
  int mm = *m, nn = *n, ldav = *lda, lworkv = *lwork;
  *info = 0;

  if (mm < 0) {
    *info = -1;
    return;
  }
  if (nn < 0) {
    *info = -2;
    return;
  }
  if (ldav < (mm > 1 ? mm : 1)) {
    *info = -4;
    return;
  }
  if (lworkv != -1 && lworkv < (nn > 1 ? nn : 1)) {
    *info = -7;
    return;
  }

  if (lworkv == -1) {
    work[0] = (double)(nn > 1 ? (nn * 32) : 1);
    return;
  }

  if (mm == 0 || nn == 0)
    return;

  int minmn = (mm < nn) ? mm : nn;

  for (int k = 0; k < minmn; k++) {
    /* Compute Householder reflection H(k) for column k */
    double alpha = a[k + k * ldav];
    double norm = 0.0;

    for (int i = k + 1; i < mm; i++) {
      norm += a[i + k * ldav] * a[i + k * ldav];
    }
    norm = sqrt(norm);

    if (norm == 0.0 && alpha >= 0.0) {
      tau[k] = 0.0;
      continue;
    }

    double sigma = (alpha < 0.0) ? sqrt(alpha * alpha + norm * norm)
                                 : -sqrt(alpha * alpha + norm * norm);

    tau[k] = (sigma - alpha) / sigma;
    double beta = 1.0 / (alpha - sigma);

    /* Scale Householder vector a[k+1:m, k] */
    for (int i = k + 1; i < mm; i++) {
      a[i + k * ldav] *= beta;
    }
    a[k + k * ldav] = sigma;

    /* Apply H(k) to trailing submatrix a[k:m, k+1:n] */
    for (int j = k + 1; j < nn; j++) {
      double gamma = a[k + j * ldav];
      for (int i = k + 1; i < mm; i++) {
        gamma += a[i + k * ldav] * a[i + j * ldav];
      }
      gamma *= tau[k];

      a[k + j * ldav] -= gamma;
      for (int i = k + 1; i < mm; i++) {
        a[i + j * ldav] -= gamma * a[i + k * ldav];
      }
    }
  }
}
norm += A[i + k * *lda] * A[i + k * *lda];
}
norm = sqrt(norm);

/* Compute Householder vector and tau */
if (norm == 0.0 && alpha >= 0.0) {
  tau[k] = 0.0;
  continue;
}

sigma = (alpha < 0.0) ? sqrt(alpha * alpha + norm * norm)
                      : -sqrt(alpha * alpha + norm * norm);

tau[k] = (sigma - alpha) / sigma;
inv_sigma = 1.0 / (alpha - sigma);

/* Scale Householder vector */
for (i = k + 1; i < *m; i++) {
  A[i + k * *lda] *= inv_sigma;
}
A[k + k * *lda] = sigma;

/* Apply Householder transformation to trailing submatrix */
for (j = k + 1; j < *n; j++) {
  beta = A[k + j * *lda];
  for (i = k + 1; i < *m; i++) {
    beta += A[i + k * *lda] * A[i + j * *lda];
  }
  beta *= tau[k];

  A[k + j * *lda] -= beta;
  for (i = k + 1; i < *m; i++) {
    A[i + j * *lda] -= beta * A[i + k * *lda];
  }
}
}
}

