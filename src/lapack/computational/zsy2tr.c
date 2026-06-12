/* zsy2tr - Complex symmetric to triangular storage */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zsy2tr_(char *uplo, int *n, double _Complex *a, int *lda, double _Complex *b, int *ldb,
                                      int *info) {
    int n_val;
    int lda_val;
    int ldb_val;

    if (info == NULL) {
        return;
    }
    if (uplo == NULL || n == NULL || a == NULL || lda == NULL || b == NULL || ldb == NULL) {
        *info = -1;
        return;
    }

    n_val = *n;
    lda_val = *lda;
    ldb_val = *ldb;

    if (*uplo != 'U' && *uplo != 'L') {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < n_val) {
        *info = -4;
        return;
    }
    if (ldb_val < n_val) {
        *info = -6;
        return;
    }

    if (*uplo == 'U') {
        for (int j = 0; j < n_val; ++j) {
            for (int i = 0; i <= j; ++i) {
                b[i + (j * ldb_val)] = a[i + (j * lda_val)];
            }
        }
    } else {
        for (int j = 0; j < n_val; ++j) {
            for (int i = j; i < n_val; ++i) {
                b[i + (j * ldb_val)] = a[i + (j * lda_val)];
            }
        }
    }

    *info = 0;
}
