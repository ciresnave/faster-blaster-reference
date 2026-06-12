/* zgrowf - Compute Frobenius growth factor */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void zgrowf_(int *m, int *n, double *a, int *lda, double *u,
                           int *ldu, double *grow, int *info) {
    int lda_value;
    int ldu_value;
    int min_leading_dimension;
    int mm;
    int nn;

    if (!info) {
        return;
    }

    if (!m) {
        *info = -1;
        return;
    }
    if (!n) {
        *info = -2;
        return;
    }
    if (!lda) {
        *info = -4;
        return;
    }
    if (!ldu) {
        *info = -6;
        return;
    }
    if (!grow) {
        *info = -7;
        return;
    }

    mm = *m;
    nn = *n;
    lda_value = *lda;
    ldu_value = *ldu;
    min_leading_dimension = (mm > 1) ? mm : 1;

    if (mm < 0) {
        *info = -1;
        return;
    }
    if (nn < 0) {
        *info = -2;
        return;
    }
    if (lda_value < min_leading_dimension) {
        *info = -4;
        return;
    }
    if (ldu_value < min_leading_dimension) {
        *info = -6;
        return;
    }

  *info = 0;

  if (mm == 0 || nn == 0) {
      *grow = 1.0;
      return;
  }
  if (!a) {
      *info = -3;
      return;
  }
  if (!u) {
      *info = -5;
      return;
  }

  // Compute ||A||_F
  double norm_a = 0.0;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + (j * lda_value));
        double re = a[idx];
        double im = a[idx + 1];
        norm_a += (re * re) + (im * im);
    }
  }
  norm_a = sqrt(norm_a);

  // Compute ||U||_F
  double norm_u = 0.0;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + (j * ldu_value));
        double re = u[idx];
        double im = u[idx + 1];
        norm_u += (re * re) + (im * im);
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
