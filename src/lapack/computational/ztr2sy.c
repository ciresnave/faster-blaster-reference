/* ztr2sy - Convert a complex triangular matrix to full symmetric storage. */
#include <fbr_export.h>

#include "../../../include/blas_attributes.h"

LAPACK_KERNEL FBR_EXPORT void ztr2sy_(char *uplo, char *diag, int *n, double _Complex *a, int *lda, double _Complex *b,
                                      int *ldb) {
    int nn;
    int lda_val;
    int ldb_val;
    int is_upper;
    int is_lower;
    int unit_diag;

    if (!uplo || !diag || !n || !a || !lda || !b || !ldb) {
        return;
    }

    nn = *n;
    lda_val = *lda;
    ldb_val = *ldb;
    is_upper = (*uplo == 'U' || *uplo == 'u');
    is_lower = (*uplo == 'L' || *uplo == 'l');
    unit_diag = (*diag == 'U' || *diag == 'u');

    if (nn <= 0 || lda_val < nn || ldb_val < nn) {
        return;
    }
    if (!is_upper && !is_lower) {
        return;
    }
    if (!unit_diag && *diag != 'N' && *diag != 'n') {
        return;
    }

    for (int j = 0; j < nn; j++) {
        for (int i = 0; i < nn; i++) {
            b[i + (j * ldb_val)] = 0.0;
        }
    }

    if (is_upper) {
        for (int j = 0; j < nn; j++) {
            for (int i = 0; i <= j; i++) {
                double _Complex value = ((unit_diag != 0) && (i == j)) ? 1.0 : a[i + (j * lda_val)];
                b[i + (j * ldb_val)] = value;
                b[j + (i * ldb_val)] = value;
            }
        }
    } else {
        for (int j = 0; j < nn; j++) {
            for (int i = j; i < nn; i++) {
                double _Complex value = ((unit_diag != 0) && (i == j)) ? 1.0 : a[i + (j * lda_val)];
                b[i + (j * ldb_val)] = value;
                b[j + (i * ldb_val)] = value;
            }
        }
    }
}
