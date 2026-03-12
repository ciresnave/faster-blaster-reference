/* spotrf - Cholesky factorization (single-precision) */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void spotrf_(char *uplo, int *n, float *a, int *lda, int *info) {
    int i, j, k;
    float ajj, inv_diag, aij;
    int is_lower = (uplo[0] == 'L' || uplo[0] == 'l');

    *info = 0;
    if (*n <= 0)
        return;

    if (is_lower) {
        for (j = 0; j < *n; j++) {
            ajj = a[j + j * *lda];
            for (k = 0; k < j; k++)
                ajj -= a[j + k * *lda] * a[j + k * *lda];
            if (ajj <= 0.0f) { *info = j + 1; return; }
            a[j + j * *lda] = sqrtf(ajj);
            if (j < *n - 1) {
                inv_diag = 1.0f / a[j + j * *lda];
                for (i = j + 1; i < *n; i++) {
                    aij = a[i + j * *lda];
                    for (k = 0; k < j; k++)
                        aij -= a[i + k * *lda] * a[j + k * *lda];
                    a[i + j * *lda] = aij * inv_diag;
                }
            }
        }
    } else {
        for (j = 0; j < *n; j++) {
            ajj = a[j + j * *lda];
            for (k = 0; k < j; k++)
                ajj -= a[k + j * *lda] * a[k + j * *lda];
            if (ajj <= 0.0f) { *info = j + 1; return; }
            a[j + j * *lda] = sqrtf(ajj);
            if (j < *n - 1) {
                inv_diag = 1.0f / a[j + j * *lda];
                for (i = j + 1; i < *n; i++) {
                    aij = a[j + i * *lda];
                    for (k = 0; k < j; k++)
                        aij -= a[k + j * *lda] * a[k + i * *lda];
                    a[j + i * *lda] = aij * inv_diag;
                }
            }
        }
    }
}


