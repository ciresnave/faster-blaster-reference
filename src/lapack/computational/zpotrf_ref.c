#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * ZPOTRF - Cholesky factorization of Hermitian positive-definite matrix (double complex)
 * Row-major storage: element (row,col) at a[row*lda + col].
 * Computes A = L*L^H (lower) or A = U^H*U (upper).
 */
FBR_EXPORT int zpotrf_ref(char uplo, int n, double _Complex *a, int lda) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (n == 0) { return 0; }

    if (uplo == 'L') {
        for (int j = 0; j < n; j++) {
            double diag = (__real__ a[(((long)j) * ((long)lda)) + j]);
            for (int k = 0; k < j; k++) {
                double _Complex ljk = a[(((long)j) * ((long)lda)) + k];
                diag -= ((__real__ ljk) * (__real__ ljk)) + ((__imag__ ljk) * (__imag__ ljk));
            }
            if (diag <= 0.0) { return j + 1; }
            double ljj = sqrt(diag);
            (__real__ a[(((long)j) * ((long)lda)) + j]) = ljj;
            (__imag__ a[(((long)j) * ((long)lda)) + j]) = 0.0;

            for (int i = j + 1; i < n; i++) {
                double _Complex aij = a[(((long)i) * ((long)lda)) + j];
                for (int k = 0; k < j; k++) {
                    double _Complex lik = a[(((long)i) * ((long)lda)) + k];
                    double _Complex ljk = a[(((long)j) * ((long)lda)) + k];
                    double re = ((__real__ lik) * (__real__ ljk)) + ((__imag__ lik) * (__imag__ ljk));
                    double im = ((__imag__ lik) * (__real__ ljk)) - ((__real__ lik) * (__imag__ ljk));
                    (__real__ aij) -= re;
                    (__imag__ aij) -= im;
                }
                a[(((long)i) * ((long)lda)) + j] = aij / ljj;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            double diag = (__real__ a[(((long)j) * ((long)lda)) + j]);
            for (int k = 0; k < j; k++) {
                double _Complex ukj = a[(((long)k) * ((long)lda)) + j];
                diag -= ((__real__ ukj) * (__real__ ukj)) + ((__imag__ ukj) * (__imag__ ukj));
            }
            if (diag <= 0.0) { return j + 1; }
            double ujj = sqrt(diag);
            (__real__ a[(((long)j) * ((long)lda)) + j]) = ujj;
            (__imag__ a[(((long)j) * ((long)lda)) + j]) = 0.0;

            for (int i = j + 1; i < n; i++) {
                double _Complex aji = a[(((long)j) * ((long)lda)) + i];
                for (int k = 0; k < j; k++) {
                    double _Complex ukj = a[(((long)k) * ((long)lda)) + j];
                    double _Complex uki = a[(((long)k) * ((long)lda)) + i];
                    double re = ((__real__ ukj) * (__real__ uki)) + ((__imag__ ukj) * (__imag__ uki));
                    double im = ((__real__ ukj) * (__imag__ uki)) - ((__imag__ ukj) * (__real__ uki));
                    (__real__ aji) -= re;
                    (__imag__ aji) -= im;
                }
                a[(((long)j) * ((long)lda)) + i] = aji / ujj;
            }
        }
    }
    return 0;
}
