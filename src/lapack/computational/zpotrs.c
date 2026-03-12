#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zpotrs_(const char *uplo, const int *n, const int *nrhs, const double_complex *A, const int *lda,
                           double_complex *B, const int *ldb, int *info) {
    int i, j, k;
    double_complex sum;
    int is_upper;

    *info = 0;
    if (*n <= 0 || *nrhs <= 0)
        return;

    is_upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (is_upper) {
        /* A = U^H * U. Solve: U^H * Y = B, then U * X = Y */

        /* Step 1: Solve U^H * Y = B (forward substitution)
         * U^H[i,k] = conj(U[k,i]) = conj(A[k + i*lda]) for k < i */
        for (j = 0; j < *nrhs; j++) {
            double_complex *b = &B[j * *ldb];
            for (i = 0; i < *n; i++) {
                sum = b[i];
                for (k = 0; k < i; k++)
                    sum -= conj(A[k + i * *lda]) * b[k];
                b[i] = sum / A[i + i * *lda]; /* A(i,i) is real */
            }
        }

        /* Step 2: Solve U * X = Y (backward substitution)
         * U[i,k] = A[i + k*lda] for k > i */
        for (j = 0; j < *nrhs; j++) {
            double_complex *b = &B[j * *ldb];
            for (i = *n - 1; i >= 0; i--) {
                sum = b[i];
                for (k = i + 1; k < *n; k++)
                    sum -= A[i + k * *lda] * b[k];
                b[i] = sum / A[i + i * *lda]; /* A(i,i) is real */
            }
        }
    } else {
        /* A = L * L^H. Solve: L * Y = B, then L^H * X = Y */

        /* Step 1: Solve L * Y = B (forward substitution)
         * L[i,k] = A[i + k*lda] for k <= i */
        for (j = 0; j < *nrhs; j++) {
            double_complex *b = &B[j * *ldb];
            for (i = 0; i < *n; i++) {
                sum = b[i];
                for (k = 0; k < i; k++)
                    sum -= A[i + k * *lda] * b[k];
                b[i] = sum / A[i + i * *lda]; /* A(i,i) is real */
            }
        }

        /* Step 2: Solve L^H * X = Y (backward substitution)
         * L^H[i,k] = conj(L[k,i]) = conj(A[k + i*lda]) for k > i */
        for (j = 0; j < *nrhs; j++) {
            double_complex *b = &B[j * *ldb];
            for (i = *n - 1; i >= 0; i--) {
                sum = b[i];
                for (k = i + 1; k < *n; k++)
                    sum -= conj(A[k + i * *lda]) * b[k];
                b[i] = sum / A[i + i * *lda]; /* A(i,i) is real */
            }
        }
    }
}

/* zpotrs: no-underscore C alias for Fortran-convention zpotrs_ */
FBR_EXPORT void zpotrs(const char *uplo, const int *n, const int *nrhs, const double_complex *A, const int *lda,
                           double_complex *B, const int *ldb, int *info) {
    zpotrs_(uplo, n, nrhs, A, lda, B, ldb, info);
}
