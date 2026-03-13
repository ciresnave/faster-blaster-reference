#include <blas_reference.h>

/* ZHETRS - Solve system using Hermitian factorization (complex double). */
LAPACK_KERNEL FBR_EXPORT void zhetrs_(char *uplo, int *n, int *nrhs, double _Complex *A, int *lda,
    int *ipiv, double _Complex *B, int *ldb, int *info) {
    if (!n || !nrhs || !lda || !ldb || !info) return;
    int n_val = *n, nrhs_val = *nrhs, lda_val = *lda, ldb_val = *ldb;
    *info = 0;
    if (n_val <= 0 || nrhs_val <= 0) return;
    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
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
            }
            for (int k = n_val - 1; k >= 0; k--)
                for (int i = k + 1; i < n_val; i++)
                    x[k] -= conj(A[i + k*lda_val]) * x[i];
        } else {
            for (int k = n_val - 1; k >= 0; k--)
                for (int i = 0; i < k; i++)
                    x[i] -= A[i + k*lda_val] * x[k];
            for (int k = 0; k < n_val; k++) {
                double _Complex diag = A[k + k*lda_val];
                if (creal(diag) == 0.0 && cimag(diag) == 0.0) { *info = k + 1; return; }
                x[k] /= diag;
            }
            for (int k = 0; k < n_val; k++)
                for (int i = 0; i < k; i++)
                    x[k] -= conj(A[i + k*lda_val]) * x[i];
        }
    }
}

FBR_EXPORT void zhetrs(char *uplo, int *n, int *nrhs, double _Complex *A, int *lda,
    int *ipiv, double _Complex *B, int *ldb, int *info) {
    zhetrs_(uplo, n, nrhs, A, lda, ipiv, B, ldb, info);
}
