/**
 * @file dlarfx2.c
 * @brief DLARFX2 - Apply Householder reflection (double)
 */

#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlarfx2_(char *side, int *m, int *n, double *v, double *tau,
                            double *c, int *ldc, double *work) {
  if (!v || !tau || !c)
    return;
  if (*tau == 0.0)
    return;

  int mm = *m;
  int nn = *n;
  double t = *tau;

  if (*side == 'L' || *side == 'l') {
    for (int j = 0; j < nn; j++) {
      double w = 0.0;
      for (int i = 0; i < mm; i++) {
        w += v[i] * c[i + j * (*ldc)];
      }
      w *= t;

      for (int i = 0; i < mm; i++) {
        c[i + j * (*ldc)] -= w * v[i];
      }
    }
  } else {
    for (int i = 0; i < mm; i++) {
      double w = 0.0;
      for (int j = 0; j < nn; j++) {
        w += c[i + j * (*ldc)] * v[j];
      }
      w *= t;

      for (int j = 0; j < nn; j++) {
        c[i + j * (*ldc)] -= w * v[j];
      }
    }
  }
}



