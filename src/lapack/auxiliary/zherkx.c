/* zherkx - Hermitian rank-k update (extended) */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zherkx_(char *uplo, char *trans, int *n, int *k,
                           double *alpha, double *a, int *lda, double *beta,
                           double *c, int *ldc) {
  if (!uplo || !trans || !n || !k || !alpha || !a || !lda || !beta || !c ||
      !ldc)
    return;

  int nn = *n, kk = *k;
  int upper = (*uplo == 'U' || *uplo == 'u');
  int notrans = (*trans == 'N' || *trans == 'n');
  double alpha_val = *alpha, beta_val = *beta;

  if (notrans) {
    // C := alpha*A*A^H + beta*C
    for (int i = 0; i < nn; i++) {
      for (int j = (upper ? i : 0); j < (upper ? nn : i + 1); j++) {
        double sum_re = 0.0, sum_im = 0.0;

        for (int l = 0; l < kk; l++) {
          int idx_a_il = 2 * (i + l * (*lda));
          int idx_a_jl = 2 * (j + l * (*lda));
          double a_il_re = a[idx_a_il], a_il_im = a[idx_a_il + 1];
          double a_jl_re = a[idx_a_jl], a_jl_im = a[idx_a_jl + 1];

          // A(i,l) * conj(A(j,l))
          sum_re += a_il_re * a_jl_re + a_il_im * a_jl_im;
          sum_im += a_il_im * a_jl_re - a_il_re * a_jl_im;
        }

        int idx_c = 2 * (i + j * (*ldc));
        double c_re = c[idx_c], c_im = c[idx_c + 1];

        c[idx_c] = alpha_val * sum_re + beta_val * c_re;
        if (i != j) {
          c[idx_c + 1] = alpha_val * sum_im + beta_val * c_im;
        } else {
          c[idx_c + 1] = 0.0; // Diagonal must be real
        }
      }
    }
  } else {
    // C := alpha*A^H*A + beta*C
    for (int i = 0; i < nn; i++) {
      for (int j = (upper ? i : 0); j < (upper ? nn : i + 1); j++) {
        double sum_re = 0.0, sum_im = 0.0;

        for (int l = 0; l < kk; l++) {
          int idx_a_li = 2 * (l + i * (*lda));
          int idx_a_lj = 2 * (l + j * (*lda));
          double a_li_re = a[idx_a_li], a_li_im = a[idx_a_li + 1];
          double a_lj_re = a[idx_a_lj], a_lj_im = a[idx_a_lj + 1];

          // conj(A(l,i)) * A(l,j)
          sum_re += a_li_re * a_lj_re + a_li_im * a_lj_im;
          sum_im += a_li_re * a_lj_im - a_li_im * a_lj_re;
        }

        int idx_c = 2 * (i + j * (*ldc));
        double c_re = c[idx_c], c_im = c[idx_c + 1];

        c[idx_c] = alpha_val * sum_re + beta_val * c_re;
        if (i != j) {
          c[idx_c + 1] = alpha_val * sum_im + beta_val * c_im;
        } else {
          c[idx_c + 1] = 0.0;
        }
      }
    }
  }
}


