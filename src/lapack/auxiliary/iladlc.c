/**
 * ILADLC - Find last non-zero column (double precision)
 *
 * PURPOSE:
 * Scans A for its last non-zero column.
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX int iladlc_(int *m, int *n, double *a, int *lda) {
  int mm = *m, nn = *n, ldav = *lda;

  if (nn == 0 || mm == 0)
    return nn;

  /* Quick return if possible */
  for (int j = nn - 1; j >= 0; j--) {
    for (int i = 0; i < mm; i++) {
      if (a[i + j * ldav] != 0.0) {
        return j + 1; /* 1-based index */
      }
    }
  }

  return 0;
}


