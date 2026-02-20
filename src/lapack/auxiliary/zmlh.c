/**
 * @file zmlh.c
 * @brief ZMLH - Complex multiply Householder from left
 * C := H * C for complex matrices (double precision complex)
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zmlh_(int *m, int *n, double *tau_re, double *tau_im,
                         double *v, int *ldv, double *c, int *ldc) {
  if (!tau_re || !tau_im || !v || !c)
    return;
  if (*m <= 0 || *n <= 0)
    return;
  if (*tau_re == 0.0 && *tau_im == 0.0)
    return;

  int mm = *m;
  int nn = *n;

  // Apply complex Householder: C := (I - tau*v*v^H) * C
  for (int j = 0; j < nn; j++) {
    // w = v^H * C(:,j) (complex dot product)
    double w_re = 0.0, w_im = 0.0;
    for (int i = 0; i < mm; i++) {
      double v_re = v[2 * i];
      double v_im = -v[2 * i + 1]; // Conjugate
      double c_re = c[2 * (i + j * (*ldc))];
      double c_im = c[2 * (i + j * (*ldc)) + 1];
      w_re += v_re * c_re - v_im * c_im;
      w_im += v_re * c_im + v_im * c_re;
    }

    // w := tau * w
    double tmp_re = (*tau_re) * w_re - (*tau_im) * w_im;
    double tmp_im = (*tau_re) * w_im + (*tau_im) * w_re;
    w_re = tmp_re;
    w_im = tmp_im;

    // C(:,j) := C(:,j) - w * v
    for (int i = 0; i < mm; i++) {
      c[2 * (i + j * (*ldc))] -= w_re * v[2 * i] - w_im * v[2 * i + 1];
      c[2 * (i + j * (*ldc)) + 1] -= w_re * v[2 * i + 1] + w_im * v[2 * i];
    }
  }
}


