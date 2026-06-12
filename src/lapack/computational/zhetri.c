#include <blas_reference.h>
#include <stdlib.h>

extern void zhetrs_(char *uplo, int *n, int *nrhs, double _Complex *A, int *lda, int *ipiv, double _Complex *B,
                    int *ldb, int *info);

/* ZHETRI - Compute inverse using Hermitian factorization (complex double). */
LAPACK_KERNEL FBR_EXPORT void zhetri_(char *uplo, int *n, double _Complex *A, int *lda,
    const int *ipiv, double _Complex *work, int *info) {
    double _Complex *inverse;
    int *pivot_data;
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
    if (!work || !ipiv) {
        *info = !work ? -6 : -5;
        return;
    }

    inverse = (double _Complex *)malloc((size_t)n_val * (size_t)n_val * sizeof(*inverse));
    if (!inverse) {
        *info = -6;
        return;
    }

    pivot_data = (int *)ipiv;
    nrhs_val = 1;
    upper = (*uplo == 'U' || *uplo == 'u');
    for (int col = 0; col < n_val; col++) {
        for (int row = 0; row < n_val; row++) {
            work[row] = 0.0 + (0.0 * _Complex_I);
        }
        work[col] = 1.0 + (0.0 * _Complex_I);
        zhetrs_(uplo, &n_val, &nrhs_val, A, &lda_val, pivot_data, work, &ldb_val, &solve_info);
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
                A[row + col * lda_val] = (row <= col) ? inverse[row + col * n_val] : conj(inverse[col + row * n_val]);
            } else {
                A[row + col * lda_val] = (row >= col) ? inverse[row + col * n_val] : conj(inverse[col + row * n_val]);
            }
        }
    }

    free(inverse);
}

