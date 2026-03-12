#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * CPOTRS - Solve system using Cholesky factorization (single complex)
 * Row-major storage: element (row,col) at a[row*lda+col], b[row*ldb+col].
 * Solves A*X=B where A=L*L^H (lower) or A=U^H*U (upper).
 */
FBR_EXPORT int cpotrs_ref(char uplo, int n, const float _Complex *a, int lda, float _Complex *b, int ldb, int nrhs) {
    if (uplo != 'L' && uplo != 'U') { return -1; }
    if (n < 0 || nrhs < 0) { return -2; }
    if (lda < ((n > 1) ? n : 1)) { return -4; }
    if (ldb < ((n > 1) ? n : 1)) { return -6; }
    if (n == 0 || nrhs == 0) { return 0; }

    if (uplo == 'L') {
        /* Forward: solve L*Y = B  (L[i][k]=a[i*lda+k] for k<i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                float _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = 0; k < i; k++) {
                    float _Complex lik = a[(((long)i) * ((long)lda)) + k];   /* L[i][k] */
                    float _Complex ykj = b[(((long)k) * ((long)ldb)) + j];   /* Y[k][j] */
                    float re = ((__real__ lik) * (__real__ ykj)) - ((__imag__ lik) * (__imag__ ykj));
                    float im = ((__imag__ lik) * (__real__ ykj)) + ((__real__ lik) * (__imag__ ykj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                /* Divide by L[i][i] (real after Cholesky) using complex division */
                float _Complex lii = a[(((long)i) * ((long)lda)) + i];
                float mag_sq = ((__real__ lii) * (__real__ lii)) + ((__imag__ lii) * (__imag__ lii));
                float re_b = ((__real__ sum) * (__real__ lii)) + ((__imag__ sum) * (__imag__ lii));
                float im_b = ((__imag__ sum) * (__real__ lii)) - ((__real__ sum) * (__imag__ lii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
        /* Back: solve L^H*X = Y  (L^H[i][k]=conj(L[k][i])=conj(a[k*lda+i]) for k>i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = i + 1; k < n; k++) {
                    float _Complex lki = a[(((long)k) * ((long)lda)) + i];   /* L[k][i] */
                    float _Complex xkj = b[(((long)k) * ((long)ldb)) + j];   /* X[k][j] */
                    /* conj(L[k][i]) * X[k][j] */
                    float re = ((__real__ lki) * (__real__ xkj)) + ((__imag__ lki) * (__imag__ xkj));
                    float im = ((__real__ lki) * (__imag__ xkj)) - ((__imag__ lki) * (__real__ xkj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                float _Complex lii = a[(((long)i) * ((long)lda)) + i];
                float mag_sq = ((__real__ lii) * (__real__ lii)) + ((__imag__ lii) * (__imag__ lii));
                float re_b = ((__real__ sum) * (__real__ lii)) + ((__imag__ sum) * (__imag__ lii));
                float im_b = ((__imag__ sum) * (__real__ lii)) - ((__real__ sum) * (__imag__ lii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
    } else {
        /* Forward: solve U^H*Y = B  (conj(U[k][i])=conj(a[k*lda+i]) for k<i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                float _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = 0; k < i; k++) {
                    float _Complex uki = a[(((long)k) * ((long)lda)) + i];   /* U[k][i] */
                    float _Complex ykj = b[(((long)k) * ((long)ldb)) + j];   /* Y[k][j] */
                    /* conj(U[k][i]) * Y[k][j] */
                    float re = ((__real__ uki) * (__real__ ykj)) + ((__imag__ uki) * (__imag__ ykj));
                    float im = ((__real__ uki) * (__imag__ ykj)) - ((__imag__ uki) * (__real__ ykj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                float _Complex uii = a[(((long)i) * ((long)lda)) + i];
                float mag_sq = ((__real__ uii) * (__real__ uii)) + ((__imag__ uii) * (__imag__ uii));
                float re_b = ((__real__ sum) * (__real__ uii)) + ((__imag__ sum) * (__imag__ uii));
                float im_b = ((__imag__ sum) * (__real__ uii)) - ((__real__ sum) * (__imag__ uii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
        /* Back: solve U*X = Y  (U[i][k]=a[i*lda+k] for k>i) */
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                float _Complex sum = b[(((long)i) * ((long)ldb)) + j];
                for (int k = i + 1; k < n; k++) {
                    float _Complex uik = a[(((long)i) * ((long)lda)) + k];   /* U[i][k] */
                    float _Complex xkj = b[(((long)k) * ((long)ldb)) + j];   /* X[k][j] */
                    float re = ((__real__ uik) * (__real__ xkj)) - ((__imag__ uik) * (__imag__ xkj));
                    float im = ((__imag__ uik) * (__real__ xkj)) + ((__real__ uik) * (__imag__ xkj));
                    (__real__ sum) -= re;
                    (__imag__ sum) -= im;
                }
                float _Complex uii = a[(((long)i) * ((long)lda)) + i];
                float mag_sq = ((__real__ uii) * (__real__ uii)) + ((__imag__ uii) * (__imag__ uii));
                float re_b = ((__real__ sum) * (__real__ uii)) + ((__imag__ sum) * (__imag__ uii));
                float im_b = ((__imag__ sum) * (__real__ uii)) - ((__real__ sum) * (__imag__ uii));
                (__real__ b[(((long)i) * ((long)ldb)) + j]) = re_b / mag_sq;
                (__imag__ b[(((long)i) * ((long)ldb)) + j]) = im_b / mag_sq;
            }
        }
    }
    return 0;
}
