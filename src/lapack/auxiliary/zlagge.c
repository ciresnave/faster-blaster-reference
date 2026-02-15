/* zlagge - Generate complex general test matrix */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>
LAPACK_AUX void zlagge_(int *m, int *n, int *kl, int *ku, double *d,
                           double *a, int *lda, int *iseed, double *work,
                           int *info) {
  if (!m || !n || !kl || !ku || !d || !a || !lda || !iseed || !info) {
    if (info)
      *info = -1;
    return;
  }

  int mm = *m, nn = *n;
  int lower = *kl, upper = *ku;
  *info = 0;

  // Initialize random seed
  if (iseed[0] >= 0) {
    srand((unsigned int)(iseed[0] + iseed[1] * 4096));
  }

  // Initialize to zero
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < mm; i++) {
      int idx = 2 * (i + j * (*lda));
      a[idx] = 0.0;
      a[idx + 1] = 0.0;
    }
  }

  // Fill band with random values, scale by diagonal
  for (int j = 0; j < nn; j++) {
    for (int i = (j > lower ? j - lower : 0); i < mm && i <= j + upper; i++) {
      int idx = 2 * (i + j * (*lda));
      double r1 = ((double)rand()) / RAND_MAX;
      double r2 = ((double)rand()) / RAND_MAX;

      if (i == j && i < nn && i < mm) {
        // Diagonal: use specified eigenvalue
        a[idx] = d[2 * i];
        a[idx + 1] = d[2 * i + 1];
      } else {
        // Off-diagonal: random value
        a[idx] = (2.0 * r1 - 1.0);
        a[idx + 1] = (2.0 * r2 - 1.0);
      }
    }
  }
}


