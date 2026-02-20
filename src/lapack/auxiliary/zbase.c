/**
 * @file zbase.c
 * @brief ZBASE - Complex matrix base initialization
 * Sets matrix to identity or base values
 */

#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zbase_(int *n, double *a, int *lda, int *info) {
  *info = 0;
  if (!a) {
    *info = -1;
    return;
  }

  int nn = *n;

  // Initialize to identity matrix (complex)
  for (int j = 0; j < nn; j++) {
    for (int i = 0; i < nn; i++) {
      int idx = 2 * (i + j * (*lda));
      if (i == j) {
        a[idx] = 1.0;     // Real part = 1
        a[idx + 1] = 0.0; // Imaginary part = 0
      } else {
        a[idx] = 0.0;
        a[idx + 1] = 0.0;
      }
    }
  }
}


