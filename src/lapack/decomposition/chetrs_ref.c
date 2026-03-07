#include "../include/complex_math_builtins.h"

/**
 * CHETRS - Solve Hermitian system A*X=B after factorisation (complex single)
 *
 * Row-major layout: a[i*lda+j] is element at row i, column j.
 * ipiv is accepted for API compatibility but is not applied (unpivoted solve).
 */
int chetrs_ref(const char *uplo, int n, int nrhs, const float _Complex *a, int lda,
               const int *ipiv, float _Complex *b, int ldb, int *info) {
    (void)ipiv;
    if (n < 0)                  { *info = -2; return -2; }
    if (nrhs < 0)               { *info = -3; return -3; }
    if (lda < (n > 1 ? n : 1)) { *info = -5; return -5; }
    if (ldb < (n > 1 ? n : 1)) { *info = -8; return -8; }
    *info = 0;

    if (*uplo == 'U' || *uplo == 'u') {
        /* Factored as A = U^H * D * U, U unit upper stored above diagonal,
         * D real diagonal (Hermitian).  Solve U^H*y=b, D*z=y, U*x=z.     */
        for (int col = 0; col < nrhs; col++) {
            /* Step 1: forward substitution — solve U^H * y = b */
            for (int i = 1; i < n; i++) {
                float _Complex sum = b[((long)i) * ldb + col];
                for (int k = 0; k < i; k++) {
                    float _Complex aik = a[((long)k) * lda + i];   /* U[k][i] */
                    float conj_re =  (__real__ aik);
                    float conj_im = -((__imag__ aik));
                    float prod_re = conj_re * (__real__ b[((long)k) * ldb + col])
                                  - conj_im * (__imag__ b[((long)k) * ldb + col]);
                    float prod_im = conj_re * (__imag__ b[((long)k) * ldb + col])
                                  + conj_im * (__real__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= prod_re;
                    (__imag__ sum) -= prod_im;
                }
                b[((long)i) * ldb + col] = sum;
            }
            /* Step 2: diagonal — solve D * z = y (D is real for Hermitian) */
            for (int i = 0; i < n; i++) {
                float diag_re = __real__ a[((long)i) * lda + i];
                float diag_im = __imag__ a[((long)i) * lda + i];
                float mag_sq = diag_re * diag_re + diag_im * diag_im;
                if (mag_sq == 0.0F) { *info = i + 1; return i + 1; }
                float div_re = (__real__ b[((long)i) * ldb + col]) * diag_re / mag_sq;
                float div_im = (__imag__ b[((long)i) * ldb + col]) * diag_re / mag_sq;
                (__real__ b[((long)i) * ldb + col]) = div_re;
                (__imag__ b[((long)i) * ldb + col]) = div_im;
            }
            /* Step 3: backward substitution — solve U * x = z */
            for (int i = n - 2; i >= 0; i--) {
                float _Complex sum = b[((long)i) * ldb + col];
                for (int k = i + 1; k < n; k++) {
                    float _Complex aik = a[((long)i) * lda + k];   /* U[i][k] */
                    float prod_re = (__real__ aik) * (__real__ b[((long)k) * ldb + col])
                                  - (__imag__ aik) * (__imag__ b[((long)k) * ldb + col]);
                    float prod_im = (__real__ aik) * (__imag__ b[((long)k) * ldb + col])
                                  + (__imag__ aik) * (__real__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= prod_re;
                    (__imag__ sum) -= prod_im;
                }
                b[((long)i) * ldb + col] = sum;
            }
        }
    } else {
        /* Factored as A = L * D * L^H, L unit lower stored below diagonal,
         * D real diagonal.  Solve L*y=b, D*z=y, L^H*x=z.                 */
        for (int col = 0; col < nrhs; col++) {
            /* Step 1: forward substitution — solve L * y = b */
            for (int i = 1; i < n; i++) {
                float _Complex sum = b[((long)i) * ldb + col];
                for (int k = 0; k < i; k++) {
                    float _Complex aik = a[((long)i) * lda + k];   /* L[i][k] */
                    float prod_re = (__real__ aik) * (__real__ b[((long)k) * ldb + col])
                                  - (__imag__ aik) * (__imag__ b[((long)k) * ldb + col]);
                    float prod_im = (__real__ aik) * (__imag__ b[((long)k) * ldb + col])
                                  + (__imag__ aik) * (__real__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= prod_re;
                    (__imag__ sum) -= prod_im;
                }
                b[((long)i) * ldb + col] = sum;
            }
            /* Step 2: diagonal — solve D * z = y */
            for (int i = 0; i < n; i++) {
                float diag_re = __real__ a[((long)i) * lda + i];
                float diag_im = __imag__ a[((long)i) * lda + i];
                float mag_sq = diag_re * diag_re + diag_im * diag_im;
                if (mag_sq == 0.0F) { *info = i + 1; return i + 1; }
                float div_re = (__real__ b[((long)i) * ldb + col]) * diag_re / mag_sq;
                float div_im = (__imag__ b[((long)i) * ldb + col]) * diag_re / mag_sq;
                (__real__ b[((long)i) * ldb + col]) = div_re;
                (__imag__ b[((long)i) * ldb + col]) = div_im;
            }
            /* Step 3: backward substitution — solve L^H * x = z */
            for (int i = n - 2; i >= 0; i--) {
                float _Complex sum = b[((long)i) * ldb + col];
                for (int k = i + 1; k < n; k++) {
                    float _Complex akl = a[((long)k) * lda + i];   /* L[k][i] */
                    float conj_re =  (__real__ akl);
                    float conj_im = -((__imag__ akl));
                    float prod_re = conj_re * (__real__ b[((long)k) * ldb + col])
                                  - conj_im * (__imag__ b[((long)k) * ldb + col]);
                    float prod_im = conj_re * (__imag__ b[((long)k) * ldb + col])
                                  + conj_im * (__real__ b[((long)k) * ldb + col]);
                    (__real__ sum) -= prod_re;
                    (__imag__ sum) -= prod_im;
                }
                b[((long)i) * ldb + col] = sum;
            }
        }
    }
    return 0;
}

