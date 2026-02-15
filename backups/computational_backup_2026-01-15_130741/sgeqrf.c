#include <math.h>

/* sgeqrf - QR factorization using Householder reflections (single precision) */
LAPACK_KERNEL void sgeqrf_(const int *m, const int *n, float *a, const int *lda, float *tau,
             float *work, const int *lwork, int *info) {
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
    work[0] = (float)(nn > 1 ? (nn * 32) : 1);
    return;
  }

  if (mm == 0 || nn == 0)
    return;

  int minmn = (mm < nn) ? mm : nn;

  for (int k = 0; k < minmn; k++) {
    /* Compute Householder reflection H(k) for column k */
    float alpha = a[k + k * ldav];
    float norm = 0.0f;

    for (int i = k + 1; i < mm; i++) {
      norm += a[i + k * ldav] * a[i + k * ldav];
    }
    norm = sqrtf(norm);

    if (norm == 0.0f && alpha >= 0.0f) {
      tau[k] = 0.0f;
      continue;
    }

    float sigma = (alpha < 0.0f) ? sqrtf(alpha * alpha + norm * norm)
                                 : -sqrtf(alpha * alpha + norm * norm);

    tau[k] = (sigma - alpha) / sigma;
    float beta = 1.0f / (alpha - sigma);

    /* Scale Householder vector a[k+1:m, k] */
    for (int i = k + 1; i < mm; i++) {
      a[i + k * ldav] *= beta;
    }
    a[k + k * ldav] = sigma;

    /* Apply H(k) to trailing submatrix a[k:m, k+1:n] */
    for (int j = k + 1; j < nn; j++) {
      float gamma = a[k + j * ldav];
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
norm = sqrtf(norm);

/* Compute Householder vector and tau */
if (norm == 0.0f && alpha >= 0.0f) {
  tau[k] = 0.0f;
  continue;
}

sigma = (alpha < 0.0f) ? sqrtf(alpha * alpha + norm * norm)
                       : -sqrtf(alpha * alpha + norm * norm);

tau[k] = (sigma - alpha) / sigma;
inv_sigma = 1.0f / (alpha - sigma);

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

