/**
 * ILADLC - Find last non-zero column (double precision)
 *
 * PURPOSE:
 * Scans A for its last non-zero column.
 */

#include <stdint.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT int iladlc_(int *m, int *n, double *a, int *lda) {
    int mm = (m != NULL) ? *m : 0;
    int nn = (n != NULL) ? *n : 0;
    int ldav = (lda != NULL) ? *lda : 1;

    if (mm <= 0 || nn <= 0 || a == NULL) {
        return 0;
    }

    if (a[((nn - 1) * ldav)] != 0.0 || a[(mm - 1) + ((nn - 1) * ldav)] != 0.0) {
        return nn;
    }

    for (int j = nn - 1; j >= 0; --j) {
        for (int i = 0; i < mm; ++i) {
            if (a[i + (j * ldav)] != 0.0) {
                return j + 1;
            }
        }
    }

  return 0;
}
