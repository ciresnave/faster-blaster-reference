#include <blas_reference.h>
#include <stdlib.h>

extern void chetrs_(char *uplo, int *n, int *nrhs, float _Complex *A, int *lda, int *ipiv, float _Complex *B, int *ldb,
                    int *info);

/* CHETRI - Compute inverse using Hermitian factorization (complex single). */
LAPACK_KERNEL FBR_EXPORT void chetri_(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float _Complex *work, int *info) {
    float _Complex *inverse;
    int lda_val;
    int ldb_val;
    int n_val;
    int nrhs_val;
    int solve_info;
    int upper;

    if (!n || !lda || !info) {
        return;
    }
    n_val = *n;
    ldb_val = n_val;
    lda_val = *lda;
    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -4;
        return;
    }
    if (n_val == 0) {
        return;
    }
    if (!work) {
        *info = -6;
        return;
    }

    inverse = (float _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(*inverse));
    if (!inverse) {
        *info = -6;
        return;
    }

    nrhs_val = 1;
    upper = (*uplo == 'U' || *uplo == 'u');
    for (int col = 0; col < n_val; col++) {
        for (int row = 0; row < n_val; row++) {
            work[row] = 0.0F + (0.0F * _Complex_I);
        }
        work[col] = 1.0F + (0.0F * _Complex_I);
        chetrs_(uplo, &n_val, &nrhs_val, A, &lda_val, ipiv, work, &ldb_val, &solve_info);
        if (solve_info != 0) {
            *info = solve_info;
            free(inverse);
            return;
        }
        for (int row = 0; row < n_val; row++) {
            inverse[row + col * n_val] = work[row];
        }
    }

    for (int col = 0; col < n_val; col++) {
        for (int row = 0; row < n_val; row++) {
            if (upper) {
                A[row + col * lda_val] = (row <= col) ? inverse[row + col * n_val] : conjf(inverse[col + row * n_val]);
            } else {
                A[row + col * lda_val] = (row >= col) ? inverse[row + col * n_val] : conjf(inverse[col + row * n_val]);
            }
        }
    }

    free(inverse);
}

