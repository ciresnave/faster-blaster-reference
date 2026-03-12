#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * CPOTRF - Cholesky factorization of Hermitian positive-definite matrix (single complex)
 * Row-major storage: element (row,col) at a[row*lda + col].
 * Computes A = L*L^H (lower) or A = U^H*U (upper).
 */
FBR_EXPORT int cpotrf_ref(char uplo, int n, float _Complex *a, int lda) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (n == 0) { return 0; }

    if (uplo == 'L') {
        /* Lower: A = L*L^H */
        for (int j = 0; j < n; j++) {
            /* Compute L[j][j] = sqrt(real(A[j][j]) - sum_k |L[j][k]|^2) */
            float diag = (__real__ a[(((long)j) * ((long)lda)) + j]);
            for (int k = 0; k < j; k++) {
                float _Complex ljk = a[(((long)j) * ((long)lda)) + k];  /* L[j][k] */
                diag -= ((__real__ ljk) * (__real__ ljk)) + ((__imag__ ljk) * (__imag__ ljk));
            }
            if (diag <= 0.0F) { return j + 1; }
            float ljj = sqrtf(diag);
            (__real__ a[(((long)j) * ((long)lda)) + j]) = ljj;
            (__imag__ a[(((long)j) * ((long)lda)) + j]) = 0.0F;

            /* Compute L[i][j] for i > j:
             *   L[i][j] = (A[i][j] - sum_k L[i][k]*conj(L[j][k])) / L[j][j]  */
            for (int i = j + 1; i < n; i++) {
                float _Complex aij = a[(((long)i) * ((long)lda)) + j];   /* A[i][j] */
                for (int k = 0; k < j; k++) {
                    float _Complex lik = a[(((long)i) * ((long)lda)) + k];  /* L[i][k] */
                    float _Complex ljk = a[(((long)j) * ((long)lda)) + k];  /* L[j][k] */
                    /* aij -= lik * conj(ljk) */
                    float re = ((__real__ lik) * (__real__ ljk)) + ((__imag__ lik) * (__imag__ ljk));
                    float im = ((__imag__ lik) * (__real__ ljk)) - ((__real__ lik) * (__imag__ ljk));
                    (__real__ aij) -= re;
                    (__imag__ aij) -= im;
                }
                a[(((long)i) * ((long)lda)) + j] = aij / ljj;
            }
        }
    } else {
        /* Upper: A = U^H*U */
        for (int j = 0; j < n; j++) {
            /* Compute U[j][j] = sqrt(real(A[j][j]) - sum_k |U[k][j]|^2) */
            float diag = (__real__ a[(((long)j) * ((long)lda)) + j]);
            for (int k = 0; k < j; k++) {
                float _Complex ukj = a[(((long)k) * ((long)lda)) + j];  /* U[k][j] */
                diag -= ((__real__ ukj) * (__real__ ukj)) + ((__imag__ ukj) * (__imag__ ukj));
            }
            if (diag <= 0.0F) { return j + 1; }
            float ujj = sqrtf(diag);
            (__real__ a[(((long)j) * ((long)lda)) + j]) = ujj;
            (__imag__ a[(((long)j) * ((long)lda)) + j]) = 0.0F;

            /* Compute U[j][i] for i > j:
             *   U[j][i] = (A[j][i] - sum_k conj(U[k][j])*U[k][i]) / U[j][j]  */
            for (int i = j + 1; i < n; i++) {
                float _Complex aji = a[(((long)j) * ((long)lda)) + i];   /* A[j][i] */
                for (int k = 0; k < j; k++) {
                    float _Complex ukj = a[(((long)k) * ((long)lda)) + j];  /* U[k][j] */
                    float _Complex uki = a[(((long)k) * ((long)lda)) + i];  /* U[k][i] */
                    /* aji -= conj(ukj) * uki */
                    float re = ((__real__ ukj) * (__real__ uki)) + ((__imag__ ukj) * (__imag__ uki));
                    float im = ((__real__ ukj) * (__imag__ uki)) - ((__imag__ ukj) * (__real__ uki));
                    (__real__ aji) -= re;
                    (__imag__ aji) -= im;
                }
                a[(((long)j) * ((long)lda)) + i] = aji / ujj;
            }
        }
    }
    return 0;
}
