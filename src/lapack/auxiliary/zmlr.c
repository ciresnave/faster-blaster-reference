/**
 * @file zmlr.c
 * @brief ZMLR - Complex multiply from right
 * C := C * H for complex matrices
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zmlr_(int *m, int *n, double *tau_re, double *tau_im,
                         double *v, int *ldv, double *c, int *ldc) {
  if (!tau_re || !tau_im || !v || !c)
    return;
  if (*m <= 0 || *n <= 0)
    return;
  if (*tau_re == 0.0 && *tau_im == 0.0)
    return;

  int mm = *m;
  int nn = *n;

  // Apply from right: C := C * (I - tau*v*v^H)
  for (int i = 0; i < mm; i++) {
    // w = C(i,:) * v (complex)
    double w_re = 0.0, w_im = 0.0;
    for (int j = 0; j < nn; j++) {
      double c_re = c[2 * (i + j * (*ldc))];
      double c_im = c[2 * (i + j * (*ldc)) + 1];
      double v_re = v[2 * j];
      double v_im = v[2 * j + 1];
      w_re += c_re * v_re - c_im * v_im;
      w_im += c_re * v_im + c_im * v_re;
    }

    // w := tau * w
    double tmp_re = (*tau_re) * w_re - (*tau_im) * w_im;
    double tmp_im = (*tau_re) * w_im + (*tau_im) * w_re;
    w_re = tmp_re;
    w_im = tmp_im;

    // C(i,:) := C(i,:) - w * v^H
    for (int j = 0; j < nn; j++) {
      double v_re = v[2 * j];
      double v_im = -v[2 * j + 1]; // Conjugate
      c[2 * (i + j * (*ldc))] -= w_re * v_re - w_im * v_im;
      c[2 * (i + j * (*ldc)) + 1] -= w_re * v_im + w_im * v_re;
    }
  }
}


