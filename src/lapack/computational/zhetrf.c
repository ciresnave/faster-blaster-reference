#include <blas_reference.h>
#include <stdlib.h>

/* ZHETRF - Hermitian matrix factorization using Bunch-Kaufman (complex double). */
LAPACK_KERNEL FBR_EXPORT void zhetrf_(char *uplo, int *n, double _Complex *A, int *lda,
    int *ipiv, double _Complex *work, int *lwork, int *info) {
    int lda_val;
    int n_val;
    double _Complex work_query;

    if (!n || !lda || !info) return;
    n_val = *n;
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
    work_query = (double _Complex)((n_val > 0) ? n_val : 1);
    if (*lwork == -1) {
        if (work) {
            work[0] = work_query;
        }
        return;
    }
    if (*lwork < 1) {
        *info = -7;
        return;
    }
    if (n_val <= 0) return;

    int upper = (uplo && (*uplo == 'U' || *uplo == 'u'));
    for (int k = 0; k < n_val; k++) {
        ipiv[k] = k + 1;
        double _Complex diag = A[k + k*lda_val];
        double diag_r = creal(diag);
        if (diag_r == 0.0) { *info = k + 1; return; }
        if (upper) {
            for (int j = k + 1; j < n_val; j++) {
                double _Complex t = A[k + j*lda_val] / diag;
                A[k + j*lda_val] = t;
                for (int i = k + 1; i <= j; i++)
                    A[i + j * lda_val] -= t * conj(A[k + i * lda_val]) * diag;
            }
        } else {
            for (int i = k + 1; i < n_val; i++) {
                double _Complex t = A[i + k*lda_val] / diag;
                A[i + k*lda_val] = t;
                for (int j = k + 1; j <= i; j++)
                    A[i + j * lda_val] -= t * conj(A[j + k * lda_val]) * diag;
            }
        }
    }

    (void)work;
}

