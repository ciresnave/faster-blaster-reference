/**
 * ILADLR - Find last non-zero row (double precision)
 *
 * PURPOSE:
 * Scans A for its last non-zero row.
 */

#include <math.h>
#include <blas_reference.h>

LAPACK_AUX int iladlr_(int *m, int *n, double *a, int *lda) {
  int mm = *m, nn = *n, ldav = *lda;

  if (mm == 0 || nn == 0)
    return mm;

  /* Quick return if possible */
  for (int i = mm - 1; i >= 0; i--) {
    for (int j = 0; j < nn; j++) {
      if (a[i + j * ldav] != 0.0) {
        return i + 1; /* 1-based index */
      }
    }
  }

  return 0;
}


