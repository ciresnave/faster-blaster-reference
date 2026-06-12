/* cgrowf - Compute Frobenius growth factor (single complex) */
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void cgrowf_(int *m, int *n, float *a, int *lda, float *u,
                           int *ldu, float *grow, int *info) {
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
      *grow = 1.0F;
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

  // ||A||_F
  float norm_a = 0.0F;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + (j * lda_value));
        float re = a[idx];
        float im = a[idx + 1];
        norm_a += (re * re) + (im * im);
    }
  }
  norm_a = sqrtf(norm_a);

  // ||U||_F
  float norm_u = 0.0F;
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + (j * ldu_value));
        float re = u[idx];
        float im = u[idx + 1];
        norm_u += (re * re) + (im * im);
    }
  }
  norm_u = sqrtf(norm_u);

  if (norm_a > 0.0F) {
      *grow = norm_u / norm_a;
  } else {
      *grow = 1.0F;
  }
}
