/**
 * @file zconst.c
 * @brief ZCONST - Set complex matrix to constant value
 * Fills matrix with specified complex constant
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zconst_(int *m, int *n, double *alpha_re, double *alpha_im,
                           double *a, int *lda) {
  if (!a || !alpha_re || !alpha_im)
    return;

  int mm = *m;
  int nn = *n;
  double re = *alpha_re;
  double im = *alpha_im;

  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      int idx = 2 * (i + j * (*lda));
      a[idx] = re;
      a[idx + 1] = im;
    }
  }
}


