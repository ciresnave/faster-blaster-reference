/* chemmx - Extended Hermitian matrix multiply for complex single precision */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include "blas_complex.h"
#include <ctype.h>
#include <math.h>
LAPACK_AUX void chemmx_(char *side, char *uplo, int *m, int *n, float *alpha,
                           float *a, int *lda, float *b, int *ldb, float *beta,
                           float *c, int *ldc) {
  int mm = *m, nn = *n, lda_val = *lda, ldb_val = *ldb, ldc_val = *ldc;
  float alpha_re = alpha[0], alpha_im = alpha[1];
  float beta_re = beta[0], beta_im = beta[1];
  char side_type = toupper(*side);
  char uplo_type = toupper(*uplo);

  if (mm == 0 || nn == 0)
    return;
  if (alpha_re == 0.0f && alpha_im == 0.0f) {
    // C := beta * C
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + j * ldc_val);
        float c_re = c[idx], c_im = c[idx + 1];
        c[idx] = beta_re * c_re - beta_im * c_im;
        c[idx + 1] = beta_re * c_im + beta_im * c_re;
      }
    }
    return;
  }

  if (side_type == 'L') {
    // C := alpha*A*B + beta*C, A is m x m Hermitian
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        float temp_re = 0.0f, temp_im = 0.0f;

        if (uplo_type == 'U') {
          // Diagonal
          int idx_diag = 2 * (i + i * lda_val);
          int idx_b = 2 * (i + j * ldb_val);
          temp_re += a[idx_diag] * b[idx_b];
          temp_im += a[idx_diag] * b[idx_b + 1];

          // Upper part
          for (int k = i + 1; k < mm; k++) {
            int idx_a = 2 * (i + k * lda_val);
            int idx_bk = 2 * (k + j * ldb_val);
            temp_re += a[idx_a] * b[idx_bk] - a[idx_a + 1] * b[idx_bk + 1];
            temp_im += a[idx_a] * b[idx_bk + 1] + a[idx_a + 1] * b[idx_bk];
          }

          // Lower part (conjugate transpose)
          for (int k = 0; k < i; k++) {
            int idx_a = 2 * (k + i * lda_val);
            int idx_bk = 2 * (k + j * ldb_val);
            temp_re += a[idx_a] * b[idx_bk] + a[idx_a + 1] * b[idx_bk + 1];
            temp_im += a[idx_a] * b[idx_bk + 1] - a[idx_a + 1] * b[idx_bk];
          }
        } else {
          // Lower storage
          for (int k = 0; k < i; k++) {
            int idx_a = 2 * (i + k * lda_val);
            int idx_bk = 2 * (k + j * ldb_val);
            temp_re += a[idx_a] * b[idx_bk] - a[idx_a + 1] * b[idx_bk + 1];
            temp_im += a[idx_a] * b[idx_bk + 1] + a[idx_a + 1] * b[idx_bk];
          }

          int idx_diag = 2 * (i + i * lda_val);
          int idx_b = 2 * (i + j * ldb_val);
          temp_re += a[idx_diag] * b[idx_b];
          temp_im += a[idx_diag] * b[idx_b + 1];

          for (int k = i + 1; k < mm; k++) {
            int idx_a = 2 * (k + i * lda_val);
            int idx_bk = 2 * (k + j * ldb_val);
            temp_re += a[idx_a] * b[idx_bk] + a[idx_a + 1] * b[idx_bk + 1];
            temp_im += a[idx_a] * b[idx_bk + 1] - a[idx_a + 1] * b[idx_bk];
          }
        }

        int idx_c = 2 * (i + j * ldc_val);
        float c_re = c[idx_c], c_im = c[idx_c + 1];
        c[idx_c] = beta_re * c_re - beta_im * c_im + alpha_re * temp_re -
                   alpha_im * temp_im;
        c[idx_c + 1] = beta_re * c_im + beta_im * c_re + alpha_re * temp_im +
                       alpha_im * temp_re;
      }
    }
  } else {
    // C := alpha*B*A + beta*C, A is n x n Hermitian
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        float temp_re = 0.0f, temp_im = 0.0f;

        for (int k = 0; k < nn; k++) {
          int idx_b = 2 * (i + k * ldb_val);
          int idx_a = 2 * (k + j * lda_val);
          if (k < j || (k == j && uplo_type == 'L')) {
            temp_re += b[idx_b] * a[idx_a] - b[idx_b + 1] * a[idx_a + 1];
            temp_im += b[idx_b + 1] * a[idx_a] + b[idx_b] * a[idx_a + 1];
          } else if (k == j) {
            temp_re += b[idx_b] * a[idx_a];
            temp_im += b[idx_b + 1] * a[idx_a];
          } else {
            int idx_a_t = 2 * (j + k * lda_val);
            temp_re += b[idx_b] * a[idx_a_t] + b[idx_b + 1] * a[idx_a_t + 1];
            temp_im += b[idx_b + 1] * a[idx_a_t] - b[idx_b] * a[idx_a_t + 1];
          }
        }

        int idx_c = 2 * (i + j * ldc_val);
        float c_re = c[idx_c], c_im = c[idx_c + 1];
        c[idx_c] = beta_re * c_re - beta_im * c_im + alpha_re * temp_re -
                   alpha_im * temp_im;
        c[idx_c + 1] = beta_re * c_im + beta_im * c_re + alpha_re * temp_im +
                       alpha_im * temp_re;
      }
    }
  }
}


