/**
 * @file strtrs.c
 * @brief Reference implementation of STRTRS (Single precision triangular solve)
 */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void strtrs_(char *uplo, char *trans, char *diag, int *n, int *nrhs,
                           float *A, int *lda, float *B, int *ldb, int *info) {
    int nn = *n;
    int nrhs_val = *nrhs;
    int lda_val = *lda;
    int ldb_val = *ldb;
    char uplo_val = *uplo;
    char trans_val = *trans;
    char diag_val = *diag;

    if (nn <= 0 || nrhs_val <= 0) { *info = 0; return; }
    *info = 0;

    int is_lower = (uplo_val == 'L' || uplo_val == 'l');
    int is_notrans = (trans_val == 'N' || trans_val == 'n');
    int is_unit = (diag_val == 'U' || diag_val == 'u');

    for (int j = 0; j < nrhs_val; j++) {
        float *b = &B[j * ldb_val];
        if (is_notrans) {
            if (is_lower) {
                for (int i = 0; i < nn; i++) {
                    float sum = b[i];
                    for (int k = 0; k < i; k++) sum -= A[i + k * lda_val] * b[k];
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0f) { *info = i + 1; return; }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            } else {
                for (int i = nn - 1; i >= 0; i--) {
                    float sum = b[i];
                    for (int k = i + 1; k < nn; k++) sum -= A[i + k * lda_val] * b[k];
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0f) { *info = i + 1; return; }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            }
        } else {
            if (is_lower) {
                for (int i = nn - 1; i >= 0; i--) {
                    float sum = b[i];
                    for (int k = i + 1; k < nn; k++) sum -= A[k + i * lda_val] * b[k];
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0f) { *info = i + 1; return; }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            } else {
                for (int i = 0; i < nn; i++) {
                    float sum = b[i];
                    for (int k = 0; k < i; k++) sum -= A[k + i * lda_val] * b[k];
                    if (!is_unit) {
                        if (A[i + i * lda_val] == 0.0f) { *info = i + 1; return; }
                        sum /= A[i + i * lda_val];
                    }
                    b[i] = sum;
                }
            }
        }
    }
}


/* strtrs: C alias for Fortran-convention strtrs_ */
FBR_EXPORT void strtrs(char *uplo, char *trans, char *diag, int *n, int *nrhs,
                           float *A, int *lda, float *B, int *ldb, int *info) {
    strtrs_(uplo, trans, diag, n, nrhs, A, lda, B, ldb, info);
}

