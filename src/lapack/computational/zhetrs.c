#include <blas_reference.h>

/* ZHETRS - Solve system using Hermitian factorization (complex double). */
LAPACK_KERNEL FBR_EXPORT void zhetrs_(char *uplo, int *n, int *nrhs, double _Complex *A, int *lda,
    int *ipiv, double _Complex *B, int *ldb, int *info) {
    int n_val;
    int nrhs_val;
    int lda_val;
    int ldb_val;
    int upper;

    if (!info) {
        return;
    }

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!n) {
        *info = -2;
        return;
    }
    if (!nrhs) {
        *info = -3;
        return;
    }
    if (!lda) {
        *info = -5;
        return;
    }
    if (!ldb) {
        *info = -8;
        return;
    }

    n_val = *n;
    nrhs_val = *nrhs;
    lda_val = *lda;
    ldb_val = *ldb;
    if (n_val < 0) {
        *info = -2;
        return;
    }
    if (nrhs_val < 0) {
        *info = -3;
        return;
    }
    if (lda_val < ((n_val > 0) ? n_val : 1)) {
        *info = -5;
        return;
    }
    if (ldb_val < ((n_val > 0) ? n_val : 1)) {
        *info = -8;
        return;
    }
    if (n_val == 0 || nrhs_val == 0) {
        return;
    }

    upper = (*uplo == 'U' || *uplo == 'u');
    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        double _Complex *x = B + rhs*ldb_val;
        if (!upper) {
            for (int k = 0; k < n_val; k++)
                for (int i = k + 1; i < n_val; i++)
                    x[i] -= A[i + k*lda_val] * x[k];
            for (int k = 0; k < n_val; k++) {
                double _Complex diag = A[k + k*lda_val];
                if (creal(diag) == 0.0 && cimag(diag) == 0.0) { *info = k + 1; return; }
                x[k] /= diag;

                (void)ipiv;
            }
            for (int k = n_val - 1; k >= 0; k--)
                for (int i = k + 1; i < n_val; i++)
                    x[k] -= conj(A[i + k*lda_val]) * x[i];
        } else {
            for (int k = 0; k < n_val; k++)
                for (int i = 0; i < k; i++)
                    x[k] -= conj(A[i + k * lda_val]) * x[i];
            for (int k = 0; k < n_val; k++) {
                double _Complex diag = A[k + k*lda_val];
                if (creal(diag) == 0.0 && cimag(diag) == 0.0) { *info = k + 1; return; }
                x[k] /= diag;
            }
            for (int k = n_val - 1; k >= 0; k--)
                for (int i = 0; i < k; i++)
                    x[i] -= A[i + k * lda_val] * x[k];
        }
    }
}

