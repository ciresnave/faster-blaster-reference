/**
 * @file dtrtrs.c
 * @brief Reference implementation of DTRTRS (Double precision triangular solve)
 */

#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void dtrtrs_(const char *uplo, const char *trans, const char *diag, int *n, int *nrhs,
                                      const double *A, int *lda, double *B, int *ldb, int *info) {

    int nn = *n;
    int nrhs_val = *nrhs;
    int lda_val = *lda;
    int ldb_val = *ldb;
    char uplo_val = *uplo;
    char trans_val = *trans;
    char diag_val = *diag;
    int is_upper = (uplo_val == 'U' || uplo_val == 'u');
    int is_lower = (uplo_val == 'L' || uplo_val == 'l');
    int is_notrans = (trans_val == 'N' || trans_val == 'n');
    int is_trans = (trans_val == 'T' || trans_val == 't' || trans_val == 'C' || trans_val == 'c');
    int is_unit = (diag_val == 'U' || diag_val == 'u');
    int is_nonunit = (diag_val == 'N' || diag_val == 'n');

    *info = 0;
    if (!is_upper && !is_lower) {
        *info = -1;
        return;
    }
    if (!is_notrans && !is_trans) {
        *info = -2;
        return;
    }
    if (!is_unit && !is_nonunit) {
        *info = -3;
        return;
    }
    if (nn < 0) {
        *info = -4;
        return;
    }
    if (nrhs_val < 0) {
        *info = -5;
        return;
    }
    if (lda_val < ((nn > 1) ? nn : 1)) {
        *info = -7;
        return;
    }
    if (ldb_val < ((nn > 1) ? nn : 1)) {
        *info = -9;
        return;
    }
    if (nn == 0 || nrhs_val == 0) {
        return;
    }

    for (int j = 0; j < nrhs_val; j++) {
        double *b = &B[j * ldb_val];

        if (is_notrans) {
            if (is_lower) {
                for (int i = 0; i < nn; i++) {
                    double sum = b[i];
                    for (int k = 0; k < i; k++) {
                        sum -= A[i + k * lda_val] * b[k];
                    }
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0) {
                            *info = i + 1;
                            return;
                        }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            } else {
                for (int i = nn - 1; i >= 0; i--) {
                    double sum = b[i];
                    for (int k = i + 1; k < nn; k++) {
                        sum -= A[i + k * lda_val] * b[k];
                    }
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0) {
                            *info = i + 1;
                            return;
                        }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            }
        } else {
            if (is_lower) {
                for (int i = nn - 1; i >= 0; i--) {
                    double sum = b[i];
                    for (int k = i + 1; k < nn; k++) {
                        sum -= A[k + i * lda_val] * b[k];
                    }
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0) {
                            *info = i + 1;
                            return;
                        }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            } else {
                for (int i = 0; i < nn; i++) {
                    double sum = b[i];
                    for (int k = 0; k < i; k++) {
                        sum -= A[k + i * lda_val] * b[k];
                    }
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0) {
                            *info = i + 1;
                            return;
                        }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            }
        }
    }
}
