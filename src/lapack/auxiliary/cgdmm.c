/* cgdmm - General diagonal matrix multiply */
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void cgdmm_(char *side, int *m, int *n, float *d, float *a,
                          int *lda, float *b, int *ldb) {
  if (!side || !m || !n || !d || !a || !lda || !b || !ldb)
    return;

  int mm = *m, nn = *n;
  int left = (*side == 'L' || *side == 'l');

  if (left) {
    // B := D*A (multiply rows by diagonal)
    for (int j = 0; j < nn; j++) {
      for (int i = 0; i < mm; i++) {
        int idx_d = 2 * i;
        int idx_a = 2 * (i + j * (*lda));
        int idx_b = 2 * (i + j * (*ldb));

        float d_re = d[idx_d], d_im = d[idx_d + 1];
        float a_re = a[idx_a], a_im = a[idx_a + 1];

        b[idx_b] = d_re * a_re - d_im * a_im;
        b[idx_b + 1] = d_re * a_im + d_im * a_re;
      }
    }
  } else {
    // B := A*D (multiply columns by diagonal)
    for (int j = 0; j < nn; j++) {
      int idx_d = 2 * j;
      float d_re = d[idx_d], d_im = d[idx_d + 1];

      for (int i = 0; i < mm; i++) {
        int idx_a = 2 * (i + j * (*lda));
        int idx_b = 2 * (i + j * (*ldb));

        float a_re = a[idx_a], a_im = a[idx_a + 1];

        b[idx_b] = a_re * d_re - a_im * d_im;
        b[idx_b + 1] = a_re * d_im + a_im * d_re;
      }
    }
  }
}


