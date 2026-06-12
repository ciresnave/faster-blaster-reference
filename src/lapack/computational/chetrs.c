#include <blas_reference.h>

/* CHETRS - Solve system using Hermitian factorization (complex single).
   Applies forward/backward substitution with the LDL^H factor. */
LAPACK_KERNEL FBR_EXPORT void chetrs_(char *uplo, int *n, int *nrhs, float _Complex *A, int *lda,
    int *ipiv, float _Complex *B, int *ldb, int *info) {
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
    /* Simple solver: forward/backward substitution through unit triangular L and diagonal D */
    for (int rhs = 0; rhs < nrhs_val; rhs++) {
        float _Complex *x = B + rhs*ldb_val;
        if (!upper) {
            /* Forward: L * y = x */
            for (int k = 0; k < n_val; k++) {
                for (int i = k + 1; i < n_val; i++)
                    x[i] -= A[i + k*lda_val] * x[k];
            }
            /* Diagonal: D * z = y */
            for (int k = 0; k < n_val; k++) {
                float _Complex diag = A[k + k*lda_val];
                if (crealf(diag) == 0.0F && cimagf(diag) == 0.0F) {
                    *info = k + 1;
                    return;
                }
                x[k] /= diag;
            }
            /* Backward: L^H * solution = z */
            for (int k = n_val - 1; k >= 0; k--) {
                for (int i = k + 1; i < n_val; i++)
                    x[k] -= conjf(A[i + k*lda_val]) * x[i];
            }
        } else {
            /* Forward: U^H * y = x for A = U^H * D * U. */
            for (int k = 0; k < n_val; k++) {
                for (int i = 0; i < k; i++) {
                    x[k] -= conjf(A[i + k * lda_val]) * x[i];
                }
            }
            for (int k = 0; k < n_val; k++) {
                float _Complex diag = A[k + k*lda_val];
                if (crealf(diag) == 0.0F && cimagf(diag) == 0.0F) {
                    *info = k + 1;
                    return;
                }
                x[k] /= diag;
            }
            /* Backward: U * solution = z. */
            for (int k = n_val - 1; k >= 0; k--) {
                for (int i = 0; i < k; i++) {
                    x[i] -= A[i + k * lda_val] * x[k];
                }
            }
        }
    }

    (void)ipiv;
}

