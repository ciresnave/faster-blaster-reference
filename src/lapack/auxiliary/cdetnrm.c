/* cdetnrm - Compute determinant norm (single complex) */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void cdetnrm_(int *n, float *a, int *lda, float *det) {
  if (!n || !a || !lda || !det)
    return;

  int nn = *n, ld = *lda;
  float det_re = 1.0f, det_im = 0.0f;

  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * ld);
    float d_re = a[idx], d_im = a[idx + 1];

    float new_re = det_re * d_re - det_im * d_im;
    float new_im = det_re * d_im + det_im * d_re;
    det_re = new_re;
    det_im = new_im;
  }

  *det = sqrtf(det_re * det_re + det_im * det_im);
}


