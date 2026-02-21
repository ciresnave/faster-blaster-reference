/**
#include "blas_complex.h"
 * @file cgrow.c
 * @brief CGROW - Apply row scaling to complex matrix
 * Scales rows by specified factors
 */
LAPACK_AUX void cgrow_(char *side, int *m, int *n, float *a, int *lda,
                          float *scale) {
  if (!a || !scale)
    return;

  int mm = *m;
  int nn = *n;
  int row_scale = (*side == 'L' || *side == 'l');

  if (row_scale) {
    // Scale rows
    for (int i = 0; i < mm; i++) {
      float s = scale[i];
      for (int j = 0; j < nn; j++) {
        int idx = 2 * (i + j * (*lda));
        a[idx] *= s;     // Real part
        a[idx + 1] *= s; // Imaginary part
      }
    }
  } else {
    // Scale columns
    for (int j = 0; j < nn; j++) {
      float s = scale[j];
      for (int i = 0; i < mm; i++) {
        int idx = 2 * (i + j * (*lda));
        a[idx] *= s;
        a[idx + 1] *= s;
      }
    }
  }
}



