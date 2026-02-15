/* zlagsy - Generate complex symmetric test matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
LAPACK_AUX void zlagsy_(int *n, int *k, double *d, double *a, int *lda,
                           int *iseed, double *work, int *info) {
  if (!n || !k || !d || !a || !lda || !iseed || !info) {
    if (info)
      *info = -1;
    return;
  }

  int nn = *n, kk = *k;
  *info = 0;

  // Initialize seed
  if (iseed[0] >= 0) {
    srand((unsigned int)(iseed[0] + iseed[1] * 4096));
  }

  // Initialize to zero
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < nn; i++) {
      int idx = 2 * (i + j * (*lda));
      a[idx] = 0.0;
      a[idx + 1] = 0.0;
    }
  }

  // Set diagonal to specified values
  for (int i = 0; i < nn; i++) {
    int idx = 2 * (i + i * (*lda));
    a[idx] = d[2 * i];
    a[idx + 1] = d[2 * i + 1];
  }

  // Fill band (k diagonals) with random values maintaining symmetry
  for (int j = 0; j < nn; j++) {
    for (int i = j + 1; i < nn && i <= j + kk; i++) {
      double r1 = ((double)rand()) / RAND_MAX;
      double r2 = ((double)rand()) / RAND_MAX;

      int idx_ij = 2 * (i + j * (*lda));
      int idx_ji = 2 * (j + i * (*lda));

      double val_re = (2.0 * r1 - 1.0);
      double val_im = (2.0 * r2 - 1.0);

      // Symmetric: A(i,j) = A(j,i)
      a[idx_ij] = val_re;
      a[idx_ij + 1] = val_im;
      a[idx_ji] = val_re;
      a[idx_ji + 1] = val_im;
    }
  }
}


