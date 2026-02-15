/* zgrowf - Compute Frobenius growth factor */
#include <math.h>
#include <blas_reference.h>

LAPACK_AUX void zgrowf_(int *m, int *n, double *a, int *lda, double *u,
                           int *ldu, double *grow, int *info) {
  if (!m || !n || !a || !lda || !u || !ldu || !grow || !info) {
    if (info)
      *info = -1;
    return;
  }

  int mm = *m, nn = *n;
  *info = 0;

  // Compute ||A||_F
  double norm_a = 0.0;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      int idx = 2 * (i + j * (*lda));
      double re = a[idx], im = a[idx + 1];
      norm_a += re * re + im * im;
    }
  }
  norm_a = sqrt(norm_a);

  // Compute ||U||_F
  double norm_u = 0.0;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      int idx = 2 * (i + j * (*ldu));
      double re = u[idx], im = u[idx + 1];
      norm_u += re * re + im * im;
    }
  }
  norm_u = sqrt(norm_u);

  // Growth factor
  if (norm_a > 0.0) {
    *grow = norm_u / norm_a;
  } else {
    *grow = 1.0;
  }
}


