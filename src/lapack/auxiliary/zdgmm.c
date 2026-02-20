/**
 * @file zdgmm.c
 * @brief ZDGMM - Complex diagonal matrix multiply
 * B := D * A or B := A * D where D is diagonal
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zdgmm_(char *side, int *m, int *n, double *a, int *lda,
                          double *x, int *incx, double *b, int *ldb) {
  if (!a || !x || !b)
    return;

  int mm = *m;
  int nn = *n;
  int left = (*side == 'L' || *side == 'l');

  if (left) {
    // B := D * A (D multiplies from left)
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx_a = 2 * (i + j * (*lda));
        int idx_d = 2 * (i * (*incx));
        int idx_b = 2 * (i + j * (*ldb));

        // Complex multiplication: (d_re + i*d_im) * (a_re + i*a_im)
        double d_re = x[idx_d];
        double d_im = x[idx_d + 1];
        double a_re = a[idx_a];
        double a_im = a[idx_a + 1];

        b[idx_b] = d_re * a_re - d_im * a_im;
        b[idx_b + 1] = d_re * a_im + d_im * a_re;
      }
    }
  } else {
    // B := A * D (D multiplies from right)
    for (int j = 0; j < nn; j++) {
      int idx_d = 2 * (j * (*incx));
      double d_re = x[idx_d];
      double d_im = x[idx_d + 1];

      for (int i = 0; i < mm; i++) {
        int idx_a = 2 * (i + j * (*lda));
        int idx_b = 2 * (i + j * (*ldb));

        double a_re = a[idx_a];
        double a_im = a[idx_a + 1];

        b[idx_b] = a_re * d_re - a_im * d_im;
        b[idx_b + 1] = a_re * d_im + a_im * d_re;
      }
    }
  }
}


