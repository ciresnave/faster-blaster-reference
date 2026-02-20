/* zher2kx - Hermitian rank-2k update (extended) */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zher2kx_(char *uplo, char *trans, int *n, int *k,
                            double *alpha, double *a, int *lda, double *b,
                            int *ldb, double *beta, double *c, int *ldc) {
  if (!uplo || !trans || !n || !k || !alpha || !a || !lda || !b || !ldb ||
      !beta || !c || !ldc)
    return;

  int nn = *n, kk = *k;
  int upper = (*uplo == 'U' || *uplo == 'u');
  int notrans = (*trans == 'N' || *trans == 'n');
  double alpha_re = alpha[0], alpha_im = alpha[1];
  double beta_val = *beta;

  if (notrans) {
    // C := alpha*A*B^H + conj(alpha)*B*A^H + beta*C
    for (int i = 0; i < nn; i++) {
      for (int j = (upper ? i : 0); j < (upper ? nn : i + 1); j++) {
        double sum_re = 0.0, sum_im = 0.0;

        for (int l = 0; l < kk; l++) {
          int idx_a_il = 2 * (i + l * (*lda));
          int idx_b_jl = 2 * (j + l * (*ldb));
          double a_il_re = a[idx_a_il], a_il_im = a[idx_a_il + 1];
          double b_jl_re = b[idx_b_jl], b_jl_im = b[idx_b_jl + 1];

          // alpha * A(i,l) * conj(B(j,l))
          double prod1_re = a_il_re * b_jl_re + a_il_im * b_jl_im;
          double prod1_im = a_il_im * b_jl_re - a_il_re * b_jl_im;
          sum_re += alpha_re * prod1_re - alpha_im * prod1_im;
          sum_im += alpha_re * prod1_im + alpha_im * prod1_re;

          // conj(alpha) * B(i,l) * conj(A(j,l))
          int idx_b_il = 2 * (i + l * (*ldb));
          int idx_a_jl = 2 * (j + l * (*lda));
          double b_il_re = b[idx_b_il], b_il_im = b[idx_b_il + 1];
          double a_jl_re = a[idx_a_jl], a_jl_im = a[idx_a_jl + 1];

          double prod2_re = b_il_re * a_jl_re + b_il_im * a_jl_im;
          double prod2_im = b_il_im * a_jl_re - b_il_re * a_jl_im;
          sum_re += alpha_re * prod2_re + alpha_im * prod2_im;
          sum_im += alpha_re * prod2_im - alpha_im * prod2_re;
        }

        int idx_c = 2 * (i + j * (*ldc));
        double c_re = c[idx_c], c_im = c[idx_c + 1];

        c[idx_c] = sum_re + beta_val * c_re;
        if (i != j) {
          c[idx_c + 1] = sum_im + beta_val * c_im;
        } else {
          c[idx_c + 1] = 0.0;
        }
      }
    }
  } else {
    // C := alpha*A^H*B + conj(alpha)*B^H*A + beta*C
    for (int i = 0; i < nn; i++) {
      for (int j = (upper ? i : 0); j < (upper ? nn : i + 1); j++) {
        double sum_re = 0.0, sum_im = 0.0;

        for (int l = 0; l < kk; l++) {
          int idx_a_li = 2 * (l + i * (*lda));
          int idx_b_lj = 2 * (l + j * (*ldb));
          double a_li_re = a[idx_a_li], a_li_im = a[idx_a_li + 1];
          double b_lj_re = b[idx_b_lj], b_lj_im = b[idx_b_lj + 1];

          double prod1_re = a_li_re * b_lj_re - a_li_im * b_lj_im;
          double prod1_im = a_li_re * b_lj_im + a_li_im * b_lj_re;
          sum_re += alpha_re * prod1_re - alpha_im * prod1_im;
          sum_im += alpha_re * prod1_im + alpha_im * prod1_re;

          int idx_b_li = 2 * (l + i * (*ldb));
          int idx_a_lj = 2 * (l + j * (*lda));
          double b_li_re = b[idx_b_li], b_li_im = b[idx_b_li + 1];
          double a_lj_re = a[idx_a_lj], a_lj_im = a[idx_a_lj + 1];

          double prod2_re = b_li_re * a_lj_re - b_li_im * a_lj_im;
          double prod2_im = b_li_re * a_lj_im + b_li_im * a_lj_re;
          sum_re += alpha_re * prod2_re + alpha_im * prod2_im;
          sum_im += alpha_re * prod2_im - alpha_im * prod2_re;
        }

        int idx_c = 2 * (i + j * (*ldc));
        double c_re = c[idx_c], c_im = c[idx_c + 1];

        c[idx_c] = sum_re + beta_val * c_re;
        if (i != j) {
          c[idx_c + 1] = sum_im + beta_val * c_im;
        } else {
          c[idx_c + 1] = 0.0;
        }
      }
    }
  }
}


