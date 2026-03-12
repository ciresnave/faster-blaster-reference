/**
 * @file dgemmt.c
 * @brief DGEMMT - triangular result matrix-matrix multiply (double precision)
 */

#include <blas_reference.h>

FBR_EXPORT void dgemmt_ref(char uplo, char transa, char transb, int n, int k,
                double alpha, const double *restrict a, int lda,
                const double *restrict b, int ldb,
                double beta, double *restrict c, int ldc) {
    if (n <= 0) return;
    const int ta = (transa == 'T' || transa == 't');
    const int tb = (transb == 'T' || transb == 't');
    const int upper = (uplo == 'U' || uplo == 'u');

    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            c[i + j * ldc] = (beta == 0.0) ? 0.0 : beta * c[i + j * ldc];
        }
    }

    if (alpha == 0.0 || k <= 0) return;

    for (int j = 0; j < n; j++) {
        const int istart = upper ? 0 : j;
        const int iend   = upper ? j + 1 : n;
        for (int i = istart; i < iend; i++) {
            double sum = 0.0;
            for (int p = 0; p < k; p++) {
                const double aip = ta ? a[p + i * lda] : a[i + p * lda];
                const double bpj = tb ? b[j + p * ldb] : b[p + j * ldb];
                sum += aip * bpj;
            }
            c[i + j * ldc] += alpha * sum;
        }
    }
}

FBR_EXPORT void dgemmt(char uplo, char transa, char transb, int n, int k,
            double alpha, const double *a, int lda,
            const double *b, int ldb,
            double beta, double *c, int ldc) {
    dgemmt_ref(uplo, transa, transb, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

FBR_EXPORT void dgemmt_(char *uplo, char *transa, char *transb, int *n, int *k,
             double *alpha, const double *a, int *lda,
             const double *b, int *ldb,
             double *beta, double *c, int *ldc) {
    dgemmt_ref(*uplo, *transa, *transb, *n, *k, *alpha, a, *lda, b, *ldb, *beta, c, *ldc);
}

