#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * ZPOTRS - Solve system using Cholesky factorization (double complex)
 * Row-major storage: element (row,col) at a[row*lda+col], b[row*ldb+col].
 * Solves A*X=B where A=L*L^H (lower) or A=U^H*U (upper).
 */
FBR_EXPORT int zpotrs_ref(char uplo, int n, const double _Complex *a, int lda, double _Complex *b, int ldb, int nrhs) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0 || nrhs < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (ldb < ((n > 1) ? n : 1)) { return -6; }
    if (n == 0 || nrhs == 0) { return 0; }

    if (uplo == 'L') {
        /* Forward: solve L*Y = B */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                double _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = 0; k < i; k++) {
                    double _Complex lik = a[(((long)i) * ((long)lda)) + k];
                    double _Complex ykj = b[(((long)k) * ((long)ldb)) + j];
                    double re = ((__real__ lik) * (__real__ ykj)) - ((__imag__ lik) * (__imag__ ykj));
                    double im = ((__imag__ lik) * (__real__ ykj)) + ((__real__ lik) * (__imag__ ykj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                double _Complex lii = a[(((long)i) * ((long)lda)) + i];
                double mag_sq = ((__real__ lii) * (__real__ lii)) + ((__imag__ lii) * (__imag__ lii));
                double re_b = ((__real__ sum) * (__real__ lii)) + ((__imag__ sum) * (__imag__ lii));
                double im_b = ((__imag__ sum) * (__real__ lii)) - ((__real__ sum) * (__imag__ lii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
        /* Back: solve L^H*X = Y */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = i + 1; k < n; k++) {
                    double _Complex lki = a[(((long)k) * ((long)lda)) + i];
                    double _Complex xkj = b[(((long)k) * ((long)ldb)) + j];
                    double re = ((__real__ lki) * (__real__ xkj)) + ((__imag__ lki) * (__imag__ xkj));
                    double im = ((__real__ lki) * (__imag__ xkj)) - ((__imag__ lki) * (__real__ xkj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                double _Complex lii = a[(((long)i) * ((long)lda)) + i];
                double mag_sq = ((__real__ lii) * (__real__ lii)) + ((__imag__ lii) * (__imag__ lii));
                double re_b = ((__real__ sum) * (__real__ lii)) + ((__imag__ sum) * (__imag__ lii));
                double im_b = ((__imag__ sum) * (__real__ lii)) - ((__real__ sum) * (__imag__ lii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
    } else {
        /* Forward: solve U^H*Y = B */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                double _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = 0; k < i; k++) {
                    double _Complex uki = a[(((long)k) * ((long)lda)) + i];
                    double _Complex ykj = b[(((long)k) * ((long)ldb)) + j];
                    double re = ((__real__ uki) * (__real__ ykj)) + ((__imag__ uki) * (__imag__ ykj));
                    double im = ((__real__ uki) * (__imag__ ykj)) - ((__imag__ uki) * (__real__ ykj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                double _Complex uii = a[(((long)i) * ((long)lda)) + i];
                double mag_sq = ((__real__ uii) * (__real__ uii)) + ((__imag__ uii) * (__imag__ uii));
                double re_b = ((__real__ sum) * (__real__ uii)) + ((__imag__ sum) * (__imag__ uii));
                double im_b = ((__imag__ sum) * (__real__ uii)) - ((__real__ sum) * (__imag__ uii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
        /* Back: solve U*X = Y */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = i + 1; k < n; k++) {
                    double _Complex uik = a[(((long)i) * ((long)lda)) + k];
                    double _Complex xkj = b[(((long)k) * ((long)ldb)) + j];
                    double re = ((__real__ uik) * (__real__ xkj)) - ((__imag__ uik) * (__imag__ xkj));
                    double im = ((__imag__ uik) * (__real__ xkj)) + ((__real__ uik) * (__imag__ xkj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                double _Complex uii = a[(((long)i) * ((long)lda)) + i];
                double mag_sq = ((__real__ uii) * (__real__ uii)) + ((__imag__ uii) * (__imag__ uii));
                double re_b = ((__real__ sum) * (__real__ uii)) + ((__imag__ sum) * (__imag__ uii));
                double im_b = ((__imag__ sum) * (__real__ uii)) - ((__real__ sum) * (__imag__ uii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
    }
    return 0;
}
