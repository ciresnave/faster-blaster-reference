/* ctbmv2 - Improved triangular band matrix-vector multiply for complex */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void ctbmv2_(char *uplo, char *trans, char *diag, int *n, int *k,
                           float *a, int *lda, float *x, int *incx) {
  int nn = *n, kk = *k, lda_val = *lda, incx_val = *incx;
  char uplo_type = toupper(*uplo);
  char trans_type = toupper(*trans);
  char diag_type = toupper(*diag);
  int nounit = (diag_type != 'U');

  if (nn == 0)
    return;

  if (trans_type == 'N') {
    // x := A*x
    if (uplo_type == 'U') {
      int jx = (nn - 1) * incx_val;
      for (int j = nn - 1; j >= 0; j--) {
        int kx = jx;
        float temp_re = x[2 * jx], temp_im = x[2 * jx + 1];
        int l = kk - (j < kk ? j : kk);
        if (nounit) {
          int idx = 2 * (kk + j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          float new_re = temp_re * a_re - temp_im * a_im;
          float new_im = temp_re * a_im + temp_im * a_re;
          temp_re = new_re;
          temp_im = new_im;
        }
        for (int i = j - 1; i >= (j - kk >= 0 ? j - kk : 0); i--) {
          kx -= incx_val;
          int idx = 2 * (l + i + j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          temp_re += a_re * x[2 * kx] - a_im * x[2 * kx + 1];
          temp_im += a_re * x[2 * kx + 1] + a_im * x[2 * kx];
        }
        x[2 * jx] = temp_re;
        x[2 * jx + 1] = temp_im;
        jx -= incx_val;
      }
    } else {
      int jx = 0;
      for (int j = 0; j < nn; j++) {
        float temp_re = x[2 * jx], temp_im = x[2 * jx + 1];
        int kx = jx;
        if (nounit) {
          int idx = 2 * (j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          float new_re = temp_re * a_re - temp_im * a_im;
          float new_im = temp_re * a_im + temp_im * a_re;
          temp_re = new_re;
          temp_im = new_im;
        }
        for (int i = j + 1; i < (j + kk + 1 < nn ? j + kk + 1 : nn); i++) {
          kx += incx_val;
          int idx = 2 * ((i - j) + j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          temp_re += a_re * x[2 * kx] - a_im * x[2 * kx + 1];
          temp_im += a_re * x[2 * kx + 1] + a_im * x[2 * kx];
        }
        x[2 * jx] = temp_re;
        x[2 * jx + 1] = temp_im;
        jx += incx_val;
      }
    }
  } else if (trans_type == 'T') {
    // x := A^T * x (transpose, no conjugate)
    if (uplo_type == 'U') {
      int jx = 0;
      for (int j = 0; j < nn; j++) {
        float temp_re = 0.0f, temp_im = 0.0f;
        int ix = jx;
        int l = kk - (j < kk ? j : kk);
        for (int i = (j - kk >= 0 ? j - kk : 0); i < j; i++) {
          int idx = 2 * (l + i + j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          temp_re += a_re * x[2 * ix] - a_im * x[2 * ix + 1];
          temp_im += a_re * x[2 * ix + 1] + a_im * x[2 * ix];
          ix += incx_val;
        }
        if (nounit) {
          int idx = 2 * (kk + j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          temp_re += a_re * x[2 * ix] - a_im * x[2 * ix + 1];
          temp_im += a_re * x[2 * ix + 1] + a_im * x[2 * ix];
        } else {
          temp_re += x[2 * ix];
          temp_im += x[2 * ix + 1];
        }
        x[2 * jx] = temp_re;
        x[2 * jx + 1] = temp_im;
        jx += incx_val;
      }
    }
  } else {
    // x := A^H * x (conjugate transpose)
    if (uplo_type == 'U') {
      int jx = 0;
      for (int j = 0; j < nn; j++) {
        float temp_re = 0.0f, temp_im = 0.0f;
        int ix = jx;
        int l = kk - (j < kk ? j : kk);
        for (int i = (j - kk >= 0 ? j - kk : 0); i < j; i++) {
          int idx = 2 * (l + i + j * lda_val);
          float a_re = a[idx], a_im = a[idx + 1];
          temp_re += a_re * x[2 * ix] + a_im * x[2 * ix + 1];
          temp_im += a_re * x[2 * ix + 1] - a_im * x[2 * ix];
          ix += incx_val;
        }
        if (nounit) {
          int idx = 2 * (kk + j * lda_val);
          temp_re += a[idx] * x[2 * ix];
          temp_im += a[idx] * x[2 * ix + 1];
        } else {
          temp_re += x[2 * ix];
          temp_im += x[2 * ix + 1];
        }
        x[2 * jx] = temp_re;
        x[2 * jx + 1] = temp_im;
        jx += incx_val;
      }
    }
  }
}


