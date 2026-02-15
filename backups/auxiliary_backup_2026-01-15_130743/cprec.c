/**
#include "blas_complex.h"
 * @file cprec.c
 * @brief CPREC - Complex preconditioner computation
 * Computes simple diagonal preconditioner for complex matrices
 */
#include <math.h>
LAPACK_AUX void cprec_(int *n, float *a, int *lda, float *diag, int *info) {
  *info = 0;
  if (!a || !diag) {
    *info = -1;
    return;
  }

  int nn = *n;
  float eps = 1.1920929e-07f;

  // Extract diagonal as preconditioner
  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * (*lda)); // Complex: 2 floats per element
    float d_re = a[idx];
    float d_im = a[idx + 1];

    // Magnitude of diagonal element
    float mag = sqrtf(d_re * d_re + d_im * d_im);

    if (mag < eps) {
      // Ill-conditioned, use regularization
      diag[2 * i] = 1.0f;
      diag[2 * i + 1] = 0.0f;
    } else {
      // Store 1/diagonal (complex reciprocal)
      diag[2 * i] = d_re / (mag * mag);
      diag[2 * i + 1] = -d_im / (mag * mag);
    }
  }
}


