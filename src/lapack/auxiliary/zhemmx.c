/* zhemmx - Hermitian matrix multiply (extended precision) */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void zhemmx_(char *side, char *uplo, int *m, int *n,
                           double *alpha, double *a, int *lda, double *b,
                           int *ldb, double *beta, double *c, int *ldc) {
  if (!side || !uplo || !m || !n || !alpha || !a || !lda || !b || !ldb ||
      !beta || !c || !ldc)
    return;

  int mm = *m, nn = *n;
  int left = (*side == 'L' || *side == 'l');
  int upper = (*uplo == 'U' || *uplo == 'u');

  double alpha_re = alpha[0], alpha_im = alpha[1];
  double beta_re = beta[0], beta_im = beta[1];

  if (left) {
    // C := alpha*A*B + beta*C where A is Hermitian m x m
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        double sum_re = 0.0, sum_im = 0.0;

        // Multiply row i of A with column j of B
        for (int k = 0; k < mm; k++) {
          // A(i,k) with Hermitian symmetry
          double a_re, a_im;
          if ((upper && k >= i) || (!upper && k <= i)) {
            int idx = 2 * (i + k * (*lda));
            a_re = a[idx];
            a_im = a[idx + 1];
            if (k == i)
              a_im = 0.0; // Diagonal is real
          } else {
            int idx = 2 * (k + i * (*lda));
            a_re = a[idx];
            a_im = -a[idx + 1]; // Conjugate
          }

          int idx_b = 2 * (k + j * (*ldb));
          double b_re = b[idx_b], b_im = b[idx_b + 1];

          sum_re += a_re * b_re - a_im * b_im;
          sum_im += a_re * b_im + a_im * b_re;
        }

        int idx_c = 2 * (i + j * (*ldc));
        double c_re = c[idx_c], c_im = c[idx_c + 1];

        // C := alpha*sum + beta*C
        double temp_re = alpha_re * sum_re - alpha_im * sum_im;
        double temp_im = alpha_re * sum_im + alpha_im * sum_re;

        c[idx_c] = temp_re + beta_re * c_re - beta_im * c_im;
        c[idx_c + 1] = temp_im + beta_re * c_im + beta_im * c_re;
      }
    }
  } else {
    // C := alpha*B*A + beta*C where A is Hermitian n x n
    for (int i = 0; i < mm; i++) {
      for (int j = 0; j < nn; j++) {
        double sum_re = 0.0, sum_im = 0.0;

        for (int k = 0; k < nn; k++) {
          int idx_b = 2 * (i + k * (*ldb));
          double b_re = b[idx_b], b_im = b[idx_b + 1];

          double a_re, a_im;
          if ((upper && j >= k) || (!upper && j <= k)) {
            int idx = 2 * (k + j * (*lda));
            a_re = a[idx];
            a_im = a[idx + 1];
            if (k == j)
              a_im = 0.0;
          } else {
            int idx = 2 * (j + k * (*lda));
            a_re = a[idx];
            a_im = -a[idx + 1];
          }

          sum_re += b_re * a_re - b_im * a_im;
          sum_im += b_re * a_im + b_im * a_re;
        }

        int idx_c = 2 * (i + j * (*ldc));
        double c_re = c[idx_c], c_im = c[idx_c + 1];

        double temp_re = alpha_re * sum_re - alpha_im * sum_im;
        double temp_im = alpha_re * sum_im + alpha_im * sum_re;

        c[idx_c] = temp_re + beta_re * c_re - beta_im * c_im;
        c[idx_c + 1] = temp_im + beta_re * c_im + beta_im * c_re;
      }
    }
  }
}


