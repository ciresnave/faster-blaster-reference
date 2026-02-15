/**
 * @file smlh.c
 * @brief SMLH - Multiply by Householder matrix from left
 * C := H * C where H = I - tau * v * v'
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void smlh_(int *m, int *n, float *tau, float *v, int *ldv,
                         float *c, int *ldc, float *work) {
  if (*m <= 0 || *n <= 0)
    return;
  if (*tau == 0.0f)
    return;

  int mm = *m;
  int nn = *n;
  float t = *tau;

  // Apply H from left: C := (I - tau*v*v') * C
  for (int j = 0; j < nn; j++) {
    // w = v' * C(:,j)
    float w = 0.0f;
    for (int i = 0; i < mm; i++) {
      w += v[i] * c[i + j * (*ldc)];
    }
    w *= t;

    // C(:,j) := C(:,j) - w * v
    for (int i = 0; i < mm; i++) {
      c[i + j * (*ldc)] -= w * v[i];
    }
  }
}


