#include "../../../include/complex_math_builtins.h"

/**
 * ZHETRS - Solve Hermitian system A*X=B (complex double precision, row-major).
 * A is stored in upper (uplo='U') or lower (uplo='L') triangle as produced by
 * zpotrf / zhetrf in row-major layout: a[row*lda + col].
 * ipiv is accepted for API compatibility but ignored (LDL^T without pivoting).
 */
int zhetrs_ref(const char *uplo, int n, int nrhs, const double _Complex *a, int lda,
               const int *ipiv, double _Complex *b, int ldb, int *info) {
    (void)ipiv;
    if (n < 0)    { *info = -2; return -2; }
    if (nrhs < 0) { *info = -3; return -3; }
    if (lda < ((n > 1) ? n : 1)) { *info = -5; return -5; }
    if (ldb < ((n > 1) ? n : 1)) { *info = -8; return -8; }
    *info = 0;

    if (*uplo == 'U') {
        /* Upper storage: A = U^H * D * U (row-major: upper triangle a[i*lda+k], k>i) */
        for (int col = 0; col < nrhs; col++) {
            /* Step 1: solve U^H * y = b  (forward, conjugate of row i stored in a[k*lda+i], k<i) */
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[((long)i) * ldb + col];
                for (int k = 0; k < i; k++) {
                    /* U^H[i,k] = conj(U[k,i]) = conj(a[k*lda+i]) */
                    double _Complex aik = a[((long)k) * lda + i];
                    double conj_re =  (__real__ aik);
                    double conj_im = -((__imag__ aik));
                    double bk_re = (__real__ b[((long)k) * ldb + col]);
                    double bk_im = (__imag__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= conj_re * bk_re - conj_im * bk_im;
                    (__imag__ sum) -= conj_re * bk_im + conj_im * bk_re;
                }
                b[((long)i) * ldb + col] = sum;
            }
            /* Step 2: solve D * z = y  (diagonal a[i*lda+i], real for Hermitian) */
            for (int i = 0; i < n; i++) {
                double diag_re = __real__ a[((long)i) * lda + i];
                double diag_im = __imag__ a[((long)i) * lda + i];
                double mag_sq = diag_re * diag_re + diag_im * diag_im;
                if (mag_sq == 0.0) { *info = i + 1; return i + 1; }
                double bi_re = (__real__ b[((long)i) * ldb + col]);
                double bi_im = (__imag__ b[((long)i) * ldb + col]);
                (__real__ b[((long)i) * ldb + col]) = bi_re * diag_re / mag_sq;
                (__imag__ b[((long)i) * ldb + col]) = bi_im * diag_re / mag_sq;
            }
            /* Step 3: solve U * x = z  (backward, a[i*lda+k], k>i) */
            for (int i = n - 2; i >= 0; i--) {
                double _Complex sum = b[((long)i) * ldb + col];
                for (int k = i + 1; k < n; k++) {
                    double _Complex aik = a[((long)i) * lda + k];
                    double bk_re = (__real__ b[((long)k) * ldb + col]);
                    double bk_im = (__imag__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= (__real__ aik) * bk_re - (__imag__ aik) * bk_im;
                    (__imag__ sum) -= (__real__ aik) * bk_im + (__imag__ aik) * bk_re;
                }
                b[((long)i) * ldb + col] = sum;
            }
        }
    } else {
        /* Lower storage: A = L * D * L^H (row-major: lower triangle a[i*lda+k], k<i) */
        for (int col = 0; col < nrhs; col++) {
            /* Step 1: solve L * y = b  (forward, a[i*lda+k], k<i) */
            for (int i = 1; i < n; i++) {
                double _Complex sum = b[((long)i) * ldb + col];
                for (int k = 0; k < i; k++) {
                    double _Complex aik = a[((long)i) * lda + k];
                    double bk_re = (__real__ b[((long)k) * ldb + col]);
                    double bk_im = (__imag__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= (__real__ aik) * bk_re - (__imag__ aik) * bk_im;
                    (__imag__ sum) -= (__real__ aik) * bk_im + (__imag__ aik) * bk_re;
                }
                b[((long)i) * ldb + col] = sum;
            }
            /* Step 2: solve D * z = y  (diagonal a[i*lda+i]) */
            for (int i = 0; i < n; i++) {
                double diag_re = __real__ a[((long)i) * lda + i];
                double diag_im = __imag__ a[((long)i) * lda + i];
                double mag_sq = diag_re * diag_re + diag_im * diag_im;
                if (mag_sq == 0.0) { *info = i + 1; return i + 1; }
                double bi_re = (__real__ b[((long)i) * ldb + col]);
                double bi_im = (__imag__ b[((long)i) * ldb + col]);
                (__real__ b[((long)i) * ldb + col]) = bi_re * diag_re / mag_sq;
                (__imag__ b[((long)i) * ldb + col]) = bi_im * diag_re / mag_sq;
            }
            /* Step 3: solve L^H * x = z  (backward, conjugate of a[k*lda+i], k>i) */
            for (int i = n - 2; i >= 0; i--) {
                double _Complex sum = b[((long)i) * ldb + col];
                for (int k = i + 1; k < n; k++) {
                    double _Complex akl = a[((long)k) * lda + i];
                    double conj_re =  (__real__ akl);
                    double conj_im = -((__imag__ akl));
                    double bk_re = (__real__ b[((long)k) * ldb + col]);
                    double bk_im = (__imag__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= conj_re * bk_re - conj_im * bk_im;
                    (__imag__ sum) -= conj_re * bk_im + conj_im * bk_re;
                }
                b[((long)i) * ldb + col] = sum;
            }
        }
    }

    return 0;
}


