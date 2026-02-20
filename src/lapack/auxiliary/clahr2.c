/* clahr2 - Reduce first nb columns to upper Hessenberg form (blocked) */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include "blas_complex.h"
#include <math.h>
#include <string.h>
LAPACK_AUX void clahr2_(int *m, int *n, int *nb, float *a, int *lda,
                           float *tau, float *t, int *ldt, float *y, int *ldy) {
  int mm = *m, nn = *n, nb_val = *nb, lda_val = *lda, ldt_val = *ldt,
      ldy_val = *ldy;

  if (mm <= 1 || nn == 0 || nb_val >= nn)
    return;

  // Block Hessenberg reduction
  for (int i = 0; i < nb_val && i < nn - 1; i++) {
    // Generate Householder reflector for column i
    // Zero out elements below first subdiagonal
    int col_len = mm - i - 1;
    if (col_len > 0) {
      // Compute norm of column below diagonal
      float alpha_re = a[2 * ((i + 1) + i * lda_val)];
      float alpha_im = a[2 * ((i + 1) + i * lda_val) + 1];
      float xnorm = 0.0f;
      for (int k = i + 2; k < mm; k++) {
        int idx = 2 * (k + i * lda_val);
        xnorm += a[idx] * a[idx] + a[idx + 1] * a[idx + 1];
      }
      xnorm = sqrtf(xnorm + alpha_re * alpha_re + alpha_im * alpha_im);

      if (xnorm > 0.0f) {
        // Compute Householder tau
        float beta = -xnorm;
        if (alpha_re < 0.0f)
          beta = xnorm;

        tau[i] = (beta - alpha_re) / beta;

        // Store reflector in column
        float scale = 1.0f / (alpha_re - beta);
        for (int k = i + 2; k < mm; k++) {
          int idx = 2 * (k + i * lda_val);
          a[idx] *= scale;
          a[idx + 1] *= scale;
        }
        a[2 * ((i + 1) + i * lda_val)] = beta;
        a[2 * ((i + 1) + i * lda_val) + 1] = 0.0f;

        // Apply reflector to trailing matrix (stored in Y)
        for (int j = i + 1; j < nn; j++) {
          float sum_re = 0.0f, sum_im = 0.0f;
          for (int k = i + 1; k < mm; k++) {
            int idx_a = 2 * (k + i * lda_val);
            int idx_mat = 2 * (k + j * lda_val);
            // Complex multiply: conj(v) * A(k,j)
            sum_re += a[idx_a] * a[idx_mat] + a[idx_a + 1] * a[idx_mat + 1];
            sum_im += a[idx_a] * a[idx_mat + 1] - a[idx_a + 1] * a[idx_mat];
          }
          // Store in Y for later application
          y[2 * (i + j * ldy_val)] = -tau[i] * sum_re;
          y[2 * (i + j * ldy_val) + 1] = -tau[i] * sum_im;
        }
      } else {
        tau[i] = 0.0f;
      }
    } else {
      tau[i] = 0.0f;
    }

    // Store T(i,i) = tau(i)
    t[2 * (i + i * ldt_val)] = tau[i];
    t[2 * (i + i * ldt_val) + 1] = 0.0f;
  }
}


