#include <blas_reference.h>

/* CHETRS - Solve system using Hermitian factorization (complex single).
   Applies forward/backward substitution with the LDL^H factor. */
LAPACK_KERNEL FBR_EXPORT void chetrs_(char *uplo, int *n, int *nrhs, float _Complex *A, int *lda,
    int *ipiv, float _Complex *B, int *ldb, int *info) {
    if (!n || !nrhs || !lda || !ldb || !info) return;
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;
    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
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
                if (crealf(diag) == 0.0f && cimagf(diag) == 0.0f) { *info = k + 1; return; }
                x[k] /= diag;
            }
            /* Backward: L^H * solution = z */
            for (int k = n_val - 1; k >= 0; k--) {
                for (int i = k + 1; i < n_val; i++)
                    x[k] -= conjf(A[i + k*lda_val]) * x[i];
            }
        } else {
            /* Backward: U * y = x */
            for (int k = n_val - 1; k >= 0; k--) {
                for (int i = 0; i < k; i++)
                    x[i] -= A[i + k*lda_val] * x[k];
            }
            for (int k = 0; k < n_val; k++) {
                float _Complex diag = A[k + k*lda_val];
                if (crealf(diag) == 0.0f && cimagf(diag) == 0.0f) { *info = k + 1; return; }
                x[k] /= diag;
            }
            for (int k = 0; k < n_val; k++) {
                for (int i = 0; i < k; i++)
                    x[k] -= conjf(A[i + k*lda_val]) * x[i];
            }
        }
    }
}

FBR_EXPORT void chetrs(char *uplo, int *n, int *nrhs, float _Complex *A, int *lda,
    int *ipiv, float _Complex *B, int *ldb, int *info) {
    chetrs_(uplo, n, nrhs, A, lda, ipiv, B, ldb, info);
}
