/* zlahr2 - Reduce first nb columns to upper Hessenberg form */
#include <math.h>
#include <blas_reference.h>
#include <string.h>

LAPACK_AUX void zlahr2_(int *m, int *n, int *nb, double *a, int *lda,
                           double *tau, double *t, int *ldt, double *y,
                           int *ldy) {
  if (!a || !tau || !t || !y)
    return;
  if (*m <= 0 || *n <= 0 || *nb <= 0)
    return;

  int mm = *m, nn = *n, nbb = *nb;
  int ldaa = *lda, ldtt = *ldt, ldyy = *ldy;

  // Reduce first nb columns
  for (int i = 0; i < nbb && i < nn - 1; i++) {
    // Generate Householder reflector H(i) to annihilate A(i+2:m,i)
    int col_len = mm - i - 1;
    if (col_len > 0) {
      // Compute norm of column below diagonal
      double alpha_r = a[2 * ((i + 1) + i * ldaa)];
      double alpha_i = a[2 * ((i + 1) + i * ldaa) + 1];
      double norm = 0.0;

      for (int k = i + 1; k < mm; k++) {
        int idx = 2 * (k + i * ldaa);
        double vr = a[idx], vi = a[idx + 1];
        norm += vr * vr + vi * vi;
      }
      norm = sqrt(norm);

      if (norm > 1e-14) {
        double beta = sqrt(alpha_r * alpha_r + alpha_i * alpha_i + norm * norm);
        if (alpha_r < 0.0)
          beta = -beta;

        tau[2 * i] = (beta - alpha_r) / beta;
        tau[2 * i + 1] = -alpha_i / beta;

        double scale = 1.0 / (alpha_r - beta);
        for (int k = i + 2; k < mm; k++) {
          int idx = 2 * (k + i * ldaa);
          a[idx] *= scale;
          a[idx + 1] *= scale;
        }

        a[2 * ((i + 1) + i * ldaa)] = beta;
        a[2 * ((i + 1) + i * ldaa) + 1] = 0.0;

        // Store Householder vector in Y
        y[2 * (i + 1 + i * ldyy)] = 1.0;
        y[2 * (i + 1 + i * ldyy) + 1] = 0.0;
        for (int k = i + 2; k < mm; k++) {
          int idx_a = 2 * (k + i * ldaa);
          int idx_y = 2 * (k + i * ldyy);
          y[idx_y] = a[idx_a];
          y[idx_y + 1] = a[idx_a + 1];
        }
      } else {
        tau[2 * i] = 0.0;
        tau[2 * i + 1] = 0.0;
      }
    } else {
      tau[2 * i] = 0.0;
      tau[2 * i + 1] = 0.0;
    }
  }
}


