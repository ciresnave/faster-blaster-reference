/**
 * @file smlr.c
 * @brief SMLR - Multiply by row vector (Householder from right)
 * C := C * H where H = I - tau * v * v'
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void smlr_(int *m, int *n, float *tau, float *v, int *ldv,
                         float *c, int *ldc, float *work) {
  if (*m <= 0 || *n <= 0)
    return;
  if (*tau == 0.0f)
    return;

  int mm = *m;
  int nn = *n;
  float t = *tau;

  // Apply H from right: C := C * (I - tau*v*v')
  for (int i = 0; i < mm; i++) {
    // w = C(i,:) * v
    float w = 0.0f;
    for (int j = 0; j < nn; j++) {
      w += c[i + j * (*ldc)] * v[j];
    }
    w *= t;

    // C(i,:) := C(i,:) - w * v'
    for (int j = 0; j < nn; j++) {
      c[i + j * (*ldc)] -= w * v[j];
    }
  }
}


