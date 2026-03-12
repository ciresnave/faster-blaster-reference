#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zpotrf_(const char *uplo, const int *n, double_complex *A, const int *lda, int *info) {
    int i, j, k;
    double ajj;
    int is_upper;

    *info = 0;
    if (*n <= 0)
        return;

    is_upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (is_upper) {
        /* Cholesky A = U^H * U, store result in upper triangle */
        for (j = 0; j < *n; j++) {
            ajj = creal(A[j + j * *lda]);
            for (k = 0; k < j; k++) {
                double_complex akj = A[k + j * *lda];
                ajj -= creal(akj) * creal(akj) + cimag(akj) * cimag(akj);
            }
            if (ajj <= 0.0) {
                *info = j + 1;
                return;
            }
            {
                double ujj = sqrt(ajj);
                A[j + j * *lda] = (double_complex)ujj;
                for (i = j + 1; i < *n; i++) {
                    double_complex aij = A[j + i * *lda];
                    for (k = 0; k < j; k++)
                        aij -= conj(A[k + j * *lda]) * A[k + i * *lda];
                    A[j + i * *lda] = aij * (1.0 / ujj);
                }
            }
        }
    } else {
        /* Cholesky A = L * L^H, store result in lower triangle */
        for (j = 0; j < *n; j++) {
            ajj = creal(A[j + j * *lda]);
            for (k = 0; k < j; k++) {
                double_complex ajk = A[j + k * *lda];
                ajj -= creal(ajk) * creal(ajk) + cimag(ajk) * cimag(ajk);
            }
            if (ajj <= 0.0) {
                *info = j + 1;
                return;
            }
            {
                double ljj = sqrt(ajj);
                A[j + j * *lda] = (double_complex)ljj;
                for (i = j + 1; i < *n; i++) {
                    double_complex aij = A[i + j * *lda];
                    for (k = 0; k < j; k++)
                        aij -= A[i + k * *lda] * conj(A[j + k * *lda]);
                    A[i + j * *lda] = aij * (1.0 / ljj);
                }
            }
        }
    }
}
