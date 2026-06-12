/* spotrf - Cholesky factorization (single-precision) */
#include <blas_reference.h>
#include <math.h>

LAPACK_KERNEL FBR_EXPORT void spotrf_(char *uplo, int *n, float *a, int *lda, int *info) {
    if (!n || !lda || !info) {
        if (info) {
            *info = 0;
        }
        return;
    }

    int i, j, k;
    float ajj, inv_diag, aij;

    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*lda < ((*n > 1) ? *n : 1)) {
        *info = -4;
        return;
    }
    if (*n == 0 || !a) {
        return;
    }

    int is_lower = (*uplo == 'L' || *uplo == 'l');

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
