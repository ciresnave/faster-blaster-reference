/* zgbmvx - Extended band matrix-vector multiply */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include "blas_complex.h"
#include <math.h>
LAPACK_AUX void zgbmvx_(char *trans, int *m, int *n, int *kl, int *ku,
                           float *alpha, float *ab, int *ldab, float *x,
                           int *incx, float *beta, float *y, int *incy) {
  int mm = *m, nn = *n, kll = *kl, kuu = *ku, ldabb = *ldab, incxx = *incx,
      incyy = *incy;
  char tr = *trans;
  if (!ab || !x || !y)
    return;
  if (mm <= 0 || nn <= 0)
    return;

  // Note: alpha, beta are complex (interleaved): [alpha_r, alpha_i, beta_r,
  // beta_i]
  double alpha_r = alpha[0], alpha_i = alpha[1];
  double beta_r = alpha[2], beta_i = alpha[3];

  int kd = kll + kuu;
  int ny = (tr == 'N') ? mm : nn;
  int nx = (tr == 'N') ? nn : mm;

  // Scale y by beta
  for (int i = 0; i < ny; i++) {
    int iy = i * incyy * 2;
    double yr = y[iy], yi = y[iy + 1];
    y[iy] = beta_r * yr - beta_i * yi;
    y[iy + 1] = beta_r * yi + beta_i * yr;
  }

  // Band matrix-vector multiply: y := alpha*A*x + y or y := alpha*A^T*x + y
  if (tr == 'N') {
    for (int j = 0; j < nn; j++) {
      int ix = j * incxx * 2;
      double xr = x[ix], xi = x[ix + 1];

      int i_start = (j > kuu) ? (j - kuu) : 0;
      int i_end = (j + kll < mm) ? (j + kll) : mm - 1;

      for (int i = i_start; i <= i_end; i++) {
        int k = kuu + i - j;
        int idx = 2 * (k + j * ldabb);
        double ar = ab[idx], ai = ab[idx + 1];

        // temp = A[i,j] * x[j]
        double temp_r = ar * xr - ai * xi;
        double temp_i = ar * xi + ai * xr;

        // y[i] += alpha * temp
        int iy = i * incyy * 2;
        y[iy] += alpha_r * temp_r - alpha_i * temp_i;
        y[iy + 1] += alpha_r * temp_i + alpha_i * temp_r;
      }
    }
  } else {
    // Transpose (no conjugate for 'T', conjugate for 'C' not shown here)
    for (int i = 0; i < mm; i++) {
      int ix = i * incxx * 2;
      double xr = x[ix], xi = x[ix + 1];

      int j_start = (i > kll) ? (i - kll) : 0;
      int j_end = (i + kuu < nn) ? (i + kuu) : nn - 1;

      for (int j = j_start; j <= j_end; j++) {
        int k = kuu + i - j;
        int idx = 2 * (k + j * ldabb);
        double ar = ab[idx], ai = ab[idx + 1];

        // temp = A[i,j]^T * x[i] (no conjugate)
        double temp_r = ar * xr - ai * xi;
        double temp_i = ar * xi + ai * xr;

        int iy = j * incyy * 2;
        y[iy] += alpha_r * temp_r - alpha_i * temp_i;
        y[iy + 1] += alpha_r * temp_i + alpha_i * temp_r;
      }
    }
  }
}


