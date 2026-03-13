#include <blas_reference.h>
#include <stdlib.h>

/* CHETRF - Hermitian matrix factorization using Bunch-Kaufman (complex single).
   Reference implementation: simple LDL^H factorization for the symmetric positive case. */
LAPACK_KERNEL FBR_EXPORT void chetrf_(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float _Complex *work, int *lwork, int *info) {
    if (!n || !lda || !info) return;
    int n_val = *n, lda_val = *lda;
    *info = 0;
    if (n_val <= 0) return;
    /* Simple diagonal pivoting (1x1 pivots only - correct for positive definite) */
    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
    for (int k = 0; k < n_val; k++) {
        ipiv[k] = k + 1;  /* 1-based */
        float _Complex diag = A[k + k*lda_val];
        float diag_r = crealf(diag);
        if (diag_r == 0.0f) { *info = k + 1; return; }
        if (upper) {
            for (int j = k + 1; j < n_val; j++) {
                float _Complex t = A[k + j*lda_val] / diag;
                A[k + j*lda_val] = t;
                for (int i = k + 1; i <= j; i++)
                    A[i + j*lda_val] -= t * conjf(A[k + i*lda_val]);
            }
        } else {
            for (int i = k + 1; i < n_val; i++) {
                float _Complex t = A[i + k*lda_val] / diag;
                A[i + k*lda_val] = t;
                for (int j = k + 1; j <= i; j++)
                    A[i + j*lda_val] -= t * conjf(A[j + k*lda_val]);
            }
        }
    }
    (void)work; (void)lwork;
}

FBR_EXPORT void chetrf(char *uplo, int *n, float _Complex *A, int *lda,
    int *ipiv, float _Complex *work, int *lwork, int *info) {
    chetrf_(uplo, n, A, lda, ipiv, work, lwork, info);
}
