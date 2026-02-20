/* chemv2 - Improved Hermitian matrix-vector multiply for complex single
 * precision */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void chemv2_(char *uplo, int *n, float *alpha, float *a, int *lda,
                           float *x, int *incx, float *beta, float *y,
                           int *incy) {
  int nn = *n, lda_val = *lda, incx_val = *incx, incy_val = *incy;
  float alpha_re = alpha[0], alpha_im = alpha[1];
  float beta_re = beta[0], beta_im = beta[1];
  char uplo_type = toupper(*uplo);

  if (nn == 0)
    return;
  if (alpha_re == 0.0f && alpha_im == 0.0f) {
    // y := beta * y
    int iy = 0;
    for (int i = 0; i < nn; i++) {
      float y_re = y[2 * iy], y_im = y[2 * iy + 1];
      y[2 * iy] = beta_re * y_re - beta_im * y_im;
      y[2 * iy + 1] = beta_re * y_im + beta_im * y_re;
      iy += incy_val;
    }
    return;
  }

  // Hermitian matrix-vector: y := alpha*A*x + beta*y
  // A is Hermitian: A(i,j) = conj(A(j,i)), diagonal is real

  if (uplo_type == 'U') {
    // Upper triangular storage
    int iy = 0;
    for (int i = 0; i < nn; i++) {
      float temp_re = 0.0f, temp_im = 0.0f;

      // Diagonal element (real for Hermitian)
      int idx_diag = 2 * (i + i * lda_val);
      int ix = i * incx_val;
      temp_re += a[idx_diag] * x[2 * ix];
      temp_im += a[idx_diag] * x[2 * ix + 1];

      // Upper triangle: A(i,j) for j > i
      int jx = (i + 1) * incx_val;
      for (int j = i + 1; j < nn; j++) {
        int idx = 2 * (i + j * lda_val);
        // temp += A(i,j) * x(j)
        temp_re += a[idx] * x[2 * jx] - a[idx + 1] * x[2 * jx + 1];
        temp_im += a[idx] * x[2 * jx + 1] + a[idx + 1] * x[2 * jx];
        jx += incx_val;
      }

      // Lower triangle: A(j,i) = conj(A(i,j)) for j > i
      jx = 0;
      for (int j = 0; j < i; j++) {
        int idx = 2 * (j + i * lda_val);
        // temp += conj(A(j,i)) * x(j)
        temp_re += a[idx] * x[2 * jx] + a[idx + 1] * x[2 * jx + 1];
        temp_im += a[idx] * x[2 * jx + 1] - a[idx + 1] * x[2 * jx];
        jx += incx_val;
      }

      // y(i) = beta*y(i) + alpha*temp
      float y_re = y[2 * iy], y_im = y[2 * iy + 1];
      float new_re = beta_re * y_re - beta_im * y_im;
      float new_im = beta_re * y_im + beta_im * y_re;
      new_re += alpha_re * temp_re - alpha_im * temp_im;
      new_im += alpha_re * temp_im + alpha_im * temp_re;
      y[2 * iy] = new_re;
      y[2 * iy + 1] = new_im;
      iy += incy_val;
    }
  } else {
    // Lower triangular storage
    int iy = 0;
    for (int i = 0; i < nn; i++) {
      float temp_re = 0.0f, temp_im = 0.0f;

      // Lower triangle: A(i,j) for j <= i
      int jx = 0;
      for (int j = 0; j < i; j++) {
        int idx = 2 * (i + j * lda_val);
        temp_re += a[idx] * x[2 * jx] - a[idx + 1] * x[2 * jx + 1];
        temp_im += a[idx] * x[2 * jx + 1] + a[idx + 1] * x[2 * jx];
        jx += incx_val;
      }

      // Diagonal (real)
      int idx_diag = 2 * (i + i * lda_val);
      int ix = i * incx_val;
      temp_re += a[idx_diag] * x[2 * ix];
      temp_im += a[idx_diag] * x[2 * ix + 1];

      // Upper triangle: A(j,i) = conj(A(i,j)) for j > i
      jx = (i + 1) * incx_val;
      for (int j = i + 1; j < nn; j++) {
        int idx = 2 * (j + i * lda_val);
        temp_re += a[idx] * x[2 * jx] + a[idx + 1] * x[2 * jx + 1];
        temp_im += a[idx] * x[2 * jx + 1] - a[idx + 1] * x[2 * jx];
        jx += incx_val;
      }

      float y_re = y[2 * iy], y_im = y[2 * iy + 1];
      float new_re = beta_re * y_re - beta_im * y_im;
      float new_im = beta_re * y_im + beta_im * y_re;
      new_re += alpha_re * temp_re - alpha_im * temp_im;
      new_im += alpha_re * temp_im + alpha_im * temp_re;
      y[2 * iy] = new_re;
      y[2 * iy + 1] = new_im;
      iy += incy_val;
    }
  }
}


