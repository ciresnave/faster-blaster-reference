#include <math.h>
#include <fbr_export.h>
#include "../../../include/complex_math_builtins.h"
/**
 * SPOTRF - Cholesky factorization of symmetric positive-definite matrix (single precision)
 * Row-major storage: element (row,col) at a[row*lda + col].
 */
FBR_EXPORT int spotrf_ref(char uplo, int n, float *a, int lda) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (n == 0) { return 0; }

    if (uplo == 'L') {
        /* Lower triangular: A = L*L^T, store L in lower triangle */
        for (int j = 0; j < n; j++) {
            /* Compute L[j][j] = sqrt(A[j][j] - sum_k L[j][k]^2) */
            float diag = a[(((long)j) * ((long)lda)) + j];
            for (int k = 0; k < j; k++) {
                float ljk = a[(((long)j) * ((long)lda)) + k];  /* L[j][k] */
                diag = diag - (ljk * ljk);
            }
            if (diag <= 0.0F) { return j + 1; }
            float ljj = sqrtf(diag);
            a[(((long)j) * ((long)lda)) + j] = ljj;

            /* Compute L[i][j] for i > j */
            for (int i = j + 1; i < n; i++) {
                float aij = a[(((long)i) * ((long)lda)) + j];  /* A[i][j] */
                for (int k = 0; k < j; k++) {
                    float lik = a[(((long)i) * ((long)lda)) + k];  /* L[i][k] */
                    float ljk = a[(((long)j) * ((long)lda)) + k];  /* L[j][k] */
                    aij = aij - (lik * ljk);
                }
                a[(((long)i) * ((long)lda)) + j] = aij / ljj;
            }
        }
    } else {
        /* Upper triangular: A = U^T*U, store U in upper triangle */
        for (int j = 0; j < n; j++) {
            /* Compute U[j][j] = sqrt(A[j][j] - sum_k U[k][j]^2) */
            float diag = a[(((long)j) * ((long)lda)) + j];
            for (int k = 0; k < j; k++) {
                float ukj = a[(((long)k) * ((long)lda)) + j];  /* U[k][j] */
                diag = diag - (ukj * ukj);
            }
            if (diag <= 0.0F) { return j + 1; }
            float ujj = sqrtf(diag);
            a[(((long)j) * ((long)lda)) + j] = ujj;

            /* Compute U[j][i] for i > j */
            for (int i = j + 1; i < n; i++) {
                float aji = a[(((long)j) * ((long)lda)) + i];  /* A[j][i] */
                for (int k = 0; k < j; k++) {
                    float ukj = a[(((long)k) * ((long)lda)) + j];  /* U[k][j] */
                    float uki = a[(((long)k) * ((long)lda)) + i];  /* U[k][i] */
                    aji = aji - (ukj * uki);
                }
                a[(((long)j) * ((long)lda)) + i] = aji / ujj;
            }
        }
    }
    return 0;
}
