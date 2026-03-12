/**
 * @file sgemmt.c
 * @brief SGEMMT - triangular result matrix-matrix multiply (single precision)
 *
 * Computes C := alpha*op(A)*op(B) + beta*C, updating only the upper or lower
 * triangle of the n*n result matrix C.
 *
 * op(X) = X when trans='N', X^T when trans='T'.
 */

#include <blas_reference.h>

FBR_EXPORT void sgemmt_ref(char uplo, char transa, char transb, int n, int k,
                float alpha, const float *restrict a, int lda,
                const float *restrict b, int ldb,
                float beta, float *restrict c, int ldc) {
    if (n <= 0) return;
    const int ta = (transa == 'T' || transa == 't');
    const int tb = (transb == 'T' || transb == 't');
    const int upper = (uplo == 'U' || uplo == 'u');

    /* Scale the output triangle by beta first */
    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            c[i + j * ldc] = (beta == 0.0f) ? 0.0f : beta * c[i + j * ldc];
        }
    }

    if (alpha == 0.0f || k <= 0) return;

    /* Accumulate alpha * op(A) * op(B) into the output triangle */
    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            float sum = 0.0f;
            for (int p = 0; p < k; p++) {
                /* element (i,p) of op(A): A is n x k if 'N', k x n if 'T' */
                const float aip = ta ? a[p + i * lda] : a[i + p * lda];
                /* element (p,j) of op(B): B is k x n if 'N', n x k if 'T' */
                const float bpj = tb ? b[j + p * ldb] : b[p + j * ldb];
                sum += aip * bpj;
            }
            c[i + j * ldc] += alpha * sum;
        }
    }
}

/* Plain-C interface (pass-by-value) */
FBR_EXPORT void sgemmt(char uplo, char transa, char transb, int n, int k,
            float alpha, const float *a, int lda,
            const float *b, int ldb,
            float beta, float *c, int ldc) {
    sgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

/* Fortran interface (pass-by-reference) */
FBR_EXPORT void sgemmt_(char *uplo, char *transa, char *transb, int *n, int *k,
             float *alpha, const float *a, int *lda,
             const float *b, int *ldb,
             float *beta, float *c, int *ldc) {
    sgemmt_ref(*uplo, *transa, *transb, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

