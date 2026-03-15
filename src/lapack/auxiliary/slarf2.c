/**
 * @file slarf2.c
 * @brief SLARF2 - Apply Householder reflection (variant with stride)
 * Similar to SLARF but allows non-unit stride in vector v
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slarf2_(char *side, int *m, int *n, float *v, int *incv,
                           float *tau, float *c, int *ldc, float *work) {
  if (!v || !tau || !c)
    return;
  if (*tau == 0.0f)
    return;

  int mm = *m;
  int nn = *n;
  float t = *tau;
  int stride = *incv;

  if (*side == 'L' || *side == 'l') {
    // Apply H from left: C := H * C = (I - tau*v*v') * C
    for (int j = 0; j < nn; j++) {
      // Compute w = v' * C(:,j)
      float w = 0.0f;
      for (int i = 0; i < mm; i++) {
        w += v[i * stride] * c[i + j * (*ldc)];
      }
      w *= t;

      // C(:,j) := C(:,j) - w * v
      for (int i = 0; i < mm; i++) {
        c[i + j * (*ldc)] -= w * v[i * stride];
      }
    }
  } else {
    // Apply H from right: C := C * H
    for (int i = 0; i < mm; i++) {
      // Compute w = C(i,:) * v
      float w = 0.0f;
      for (int j = 0; j < nn; j++) {
        w += c[i + j * (*ldc)] * v[j * stride];
      }
      w *= t;

      // C(i,:) := C(i,:) - w * v'
      for (int j = 0; j < nn; j++) {
        c[i + j * (*ldc)] -= w * v[j * stride];
      }
    }
  }
}



