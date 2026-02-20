/* zhemv2 - Hermitian matrix-vector multiply (variant) */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zhemv2_(char *uplo, int *n, double *alpha, double *a,
                           int *lda, double *x, int *incx, double *beta,
                           double *y, int *incy) {
  if (!uplo || !n || !alpha || !a || !lda || !x || !incx || !beta || !y ||
      !incy)
    return;

  int nn = *n, ix = *incx, iy = *incy;
  int upper = (*uplo == 'U' || *uplo == 'u');

  double alpha_re = alpha[0], alpha_im = alpha[1];
  double beta_re = beta[0], beta_im = beta[1];

  // Compute y := alpha*A*x + beta*y
  for (int i = 0; i < nn; i++) {
    double sum_re = 0.0, sum_im = 0.0;

    for (int j = 0; j < nn; j++) {
      // Get A(i,j) with Hermitian property
      double a_re, a_im;
      if ((upper && j >= i) || (!upper && j <= i)) {
        int idx = 2 * (i + j * (*lda));
        a_re = a[idx];
        a_im = a[idx + 1];
        if (i == j)
          a_im = 0.0; // Diagonal real
      } else {
        int idx = 2 * (j + i * (*lda));
        a_re = a[idx];
        a_im = -a[idx + 1]; // Conjugate
      }

      int idx_x = 2 * (j * ix);
      double x_re = x[idx_x], x_im = x[idx_x + 1];

      sum_re += a_re * x_re - a_im * x_im;
      sum_im += a_re * x_im + a_im * x_re;
    }

    int idx_y = 2 * (i * iy);
    double y_re = y[idx_y], y_im = y[idx_y + 1];

    // y := alpha*sum + beta*y
    double temp_re = alpha_re * sum_re - alpha_im * sum_im;
    double temp_im = alpha_re * sum_im + alpha_im * sum_re;

    y[idx_y] = temp_re + beta_re * y_re - beta_im * y_im;
    y[idx_y + 1] = temp_im + beta_re * y_im + beta_im * y_re;
  }
}


