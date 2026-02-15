/* cgrowf - Compute Frobenius growth factor (single complex) */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void cgrowf_(int *m, int *n, float *a, int *lda, float *u,
                           int *ldu, float *grow, int *info) {
  if (!m || !n || !a || !lda || !u || !ldu || !grow || !info) {
    if (info)
      *info = -1;
    return;
  }

  int mm = *m, nn = *n;
  *info = 0;

  // ||A||_F
  float norm_a = 0.0f;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      int idx = 2 * (i + j * (*lda));
      float re = a[idx], im = a[idx + 1];
      norm_a += re * re + im * im;
    }
  }
  norm_a = sqrtf(norm_a);

  // ||U||_F
  float norm_u = 0.0f;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      int idx = 2 * (i + j * (*ldu));
      float re = u[idx], im = u[idx + 1];
      norm_u += re * re + im * im;
    }
  }
  norm_u = sqrtf(norm_u);

  if (norm_a > 0.0f) {
    *grow = norm_u / norm_a;
  } else {
    *grow = 1.0f;
  }
}


