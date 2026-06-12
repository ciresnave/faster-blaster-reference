/**
 * ILADLR - Find last non-zero row (double precision)
 *
 * PURPOSE:
 * Scans A for its last non-zero row.
 */

#include <stdint.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT int iladlr_(int *m, int *n, double *a, int *lda) {
    int mm = (m != NULL) ? *m : 0;
    int nn = (n != NULL) ? *n : 0;
    int ldav = (lda != NULL) ? *lda : 1;
    int last_row = 0;

    if (mm <= 0 || nn <= 0 || a == NULL) {
        return 0;
    }

    if (a[mm - 1] != 0.0 || a[(mm - 1) + ((nn - 1) * ldav)] != 0.0) {
        return mm;
    }

    for (int j = 0; j < nn; ++j) {
        int i = mm - 1;
        while (i >= 0 && a[i + (j * ldav)] == 0.0) {
            --i;
        }
        if (i + 1 > last_row) {
            last_row = i + 1;
        }
    }

    return last_row;
}
