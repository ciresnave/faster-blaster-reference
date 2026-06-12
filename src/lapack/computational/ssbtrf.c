#include <blas_reference.h>
#include <math.h>

/* SSBTRF - Cholesky factorization of symmetric band matrix (single). */
LAPACK_KERNEL FBR_EXPORT void ssbtrf_(char *uplo, int *n, int *kd, float *ab, int *ldab, int *info) {
    if (!info) {
        return;
    }
    *info = 0;
    if (!uplo || (*uplo != 'U' && *uplo != 'u' && *uplo != 'L' && *uplo != 'l')) {
        *info = -1;
        return;
    }
    if (!n || *n < 0) {
        *info = -2;
        return;
    }
    if (!kd || *kd < 0) {
        *info = -3;
        return;
    }
    if (!ldab || *ldab < *kd + 1) {
        *info = -5;
        return;
    }
    if (*n == 0) {
        return;
    }

    int diag_row = (*uplo == 'U' || *uplo == 'u') ? *kd : 0;
    for (int j = 0; j < *n; j++) {
        float diag = ab[diag_row + (j * (*ldab))];
        if (diag <= 0.0F) {
            *info = j + 1;
            return;
        }
        ab[diag_row + (j * (*ldab))] = sqrtf(diag);
    }
}
