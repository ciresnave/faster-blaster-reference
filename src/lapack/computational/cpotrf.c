#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void cpotrf_(const char *uplo, const int *n, float_complex *A,
                            const int *lda, int *info)
{
    int i, j, k;
    float ajj;
    int is_upper;

    *info = 0;
    if (*n <= 0) return;

    is_upper = (uplo[0] == 'U' || uplo[0] == 'u');

    if (is_upper) {
        /* Cholesky A = U^H * U, store result in upper triangle */
        for (j = 0; j < *n; j++) {
            /* ajj = A(j,j).real - sum_{k<j} |A(k,j)|^2 */
            ajj = crealf(A[j + j * *lda]);
            for (k = 0; k < j; k++) {
                float_complex akj = A[k + j * *lda];
                ajj -= crealf(akj) * crealf(akj) + cimagf(akj) * cimagf(akj);
            }
            if (ajj <= 0.0f) { *info = j + 1; return; }
            float ujj = sqrtf(ajj);
            A[j + j * *lda] = (float_complex)ujj;

            /* Update row j: A(j,i) for i > j */
            for (i = j + 1; i < *n; i++) {
                float_complex aij = A[j + i * *lda];
                for (k = 0; k < j; k++)
                    aij -= conjf(A[k + j * *lda]) * A[k + i * *lda];
                A[j + i * *lda] = aij * (1.0f / ujj);
            }
        }
    } else {
        /* Cholesky A = L * L^H, store result in lower triangle */
        for (j = 0; j < *n; j++) {
            ajj = crealf(A[j + j * *lda]);
            for (k = 0; k < j; k++) {
                float_complex ajk = A[j + k * *lda];
                ajj -= crealf(ajk) * crealf(ajk) + cimagf(ajk) * cimagf(ajk);
            }
            if (ajj <= 0.0f) { *info = j + 1; return; }
            float ljj = sqrtf(ajj);
            A[j + j * *lda] = (float_complex)ljj;

            /* Update column j: A(i,j) for i > j */
            for (i = j + 1; i < *n; i++) {
                float_complex aij = A[i + j * *lda];
                for (k = 0; k < j; k++)
                    aij -= A[i + k * *lda] * conjf(A[j + k * *lda]);
                A[i + j * *lda] = aij * (1.0f / ljj);
            }
        }
    }
}
