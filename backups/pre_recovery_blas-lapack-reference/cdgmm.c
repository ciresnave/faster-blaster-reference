/**
#include "blas_complex.h"
 * @file cdgmm.c
 * @brief CDGMM - Complex diagonal multiply (single precision)
 */
LAPACK_AUX void cdgmm_(char *side, int *m, int *n, float *a, int *lda,
                          float *x, int *incx, float *b, int *ldb) {
  if (!a || !x || !b)
    return;

  int mm = *m;
  int nn = *n;
  int left = (*side == 'L' || *side == 'l');

  if (left) {
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx_a = 2 * (i + j * (*lda));
        int idx_d = 2 * (i * (*incx));
        int idx_b = 2 * (i + j * (*ldb));

        float d_re = x[idx_d];
        float d_im = x[idx_d + 1];
        float a_re = a[idx_a];
        float a_im = a[idx_a + 1];

        b[idx_b] = d_re * a_re - d_im * a_im;
        b[idx_b + 1] = d_re * a_im + d_im * a_re;
      }
    }
  } else {
    for (int j = 0; j < nn; j++) {
      int idx_d = 2 * (j * (*incx));
      float d_re = x[idx_d];
      float d_im = x[idx_d + 1];

      for (int i = 0; i < mm; i++) {
        int idx_a = 2 * (i + j * (*lda));
        int idx_b = 2 * (i + j * (*ldb));

        float a_re = a[idx_a];
        float a_im = a[idx_a + 1];

        b[idx_b] = a_re * d_re - a_im * d_im;
        b[idx_b + 1] = a_re * d_im + a_im * d_re;
      }
    }
  }
}



