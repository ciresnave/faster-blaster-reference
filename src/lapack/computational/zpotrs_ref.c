#include "../../../include/complex_math_builtins.h"
#include <math.h>

/**
 * ZPOTRS - Solve system using Cholesky factorization (double complex)
 *
 * Solves A*X = B where A = L*L^H (or U^H*U) from Cholesky factorization
 *
 * Parameters:
 *  uplo  - 'L' for lower, 'U' for upper
 *  n     - Order of matrix A
 *  a     - Cholesky factor (L or U), dimension (lda, n)
 *  lda   - Leading dimension of A
 *  b     - Right-hand side matrix B, dimension (ldb, nrhs)
 *  ldb   - Leading dimension of B
 *  nrhs  - Number of right-hand sides
 *
 * Returns:
 *  0 on success
 */
int zpotrs_ref(char uplo, int n, const double _Complex *a, int lda, double _Complex *b, int ldb, int nrhs) {
    if (uplo != 'L' && uplo != 'U') {
        return -1;
    }
    
    if (n < 0 || nrhs < 0) {
        return -2;
    }
    
    if (lda < ((n > 1) ? n : 1)) {
        return -4;
    }
    
    if (ldb < ((n > 1) ? n : 1)) {
        return -6;
    }
    
    if (n == 0 || nrhs == 0) {
        return 0;
    }
    
    if (uplo == 'L') {
        // Solve L*Y = B (forward substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = 0; i < n; i++) {
                double _Complex sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = 0; k < i; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double _Complex bkj = b[k + (((long)j) * ((long)ldb))];
                    double re = ((__real__ aik) * (__real__ bkj)) - ((__imag__ aik) * (__imag__ bkj));
                    double im = ((__imag__ aik) * (__real__ bkj)) + ((__real__ aik) * (__imag__ bkj));
                    (__real__ sum) = (__real__ sum) - re;
                    (__imag__ sum) = (__imag__ sum) - im;
                }
                
                double _Complex aii = a[i + (((long)i) * ((long)lda))];
                double mag_sq = ((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii));
                double re = ((__real__ sum) * (__real__ aii)) + ((__imag__ sum) * (__imag__ aii));
                double im = ((__imag__ sum) * (__real__ aii)) - ((__real__ sum) * (__imag__ aii));
                (__real__ b[i + (((long)j) * ((long)ldb))]) = re / mag_sq;
                (__imag__ b[i + (((long)j) * ((long)ldb))]) = im / mag_sq;
            }
        }
        
        // Solve L^H*X = Y (back substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double _Complex sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = i + 1; k < n; k++) {
                    double _Complex aki = a[k + (((long)i) * ((long)lda))];
                    double _Complex bkj = b[k + (((long)j) * ((long)ldb))];
                    // aki_conj * bkj
                    double re = ((__real__ aki) * (__real__ bkj)) + ((__imag__ aki) * (__imag__ bkj));
                    double im = ((__real__ aki) * (__imag__ bkj)) - ((__imag__ aki) * (__real__ bkj));
                    (__real__ sum) = (__real__ sum) - re;
                    (__imag__ sum) = (__imag__ sum) - im;
                }
                
                double _Complex aii = a[i + (((long)i) * ((long)lda))];
                double mag_sq = ((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii));
                double re = ((__real__ sum) * (__real__ aii)) + ((__imag__ sum) * (__imag__ aii));
                double im = ((__imag__ sum) * (__real__ aii)) - ((__real__ sum) * (__imag__ aii));
                (__real__ b[i + (((long)j) * ((long)ldb))]) = re / mag_sq;
                (__imag__ b[i + (((long)j) * ((long)ldb))]) = im / mag_sq;
            }
        }
    } else {
        // Solve U^H*Y = B (back substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double _Complex sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = i + 1; k < n; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double _Complex bkj = b[k + (((long)j) * ((long)ldb))];
                    // aik_conj * bkj
                    double re = ((__real__ aik) * (__real__ bkj)) + ((__imag__ aik) * (__imag__ bkj));
                    double im = ((__real__ aik) * (__imag__ bkj)) - ((__imag__ aik) * (__real__ bkj));
                    (__real__ sum) = (__real__ sum) - re;
                    (__imag__ sum) = (__imag__ sum) - im;
                }
                
                double _Complex aii = a[i + (((long)i) * ((long)lda))];
                double mag_sq = ((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii));
                double re = ((__real__ sum) * (__real__ aii)) + ((__imag__ sum) * (__imag__ aii));
                double im = ((__imag__ sum) * (__real__ aii)) - ((__real__ sum) * (__imag__ aii));
                (__real__ b[i + (((long)j) * ((long)ldb))]) = re / mag_sq;
                (__imag__ b[i + (((long)j) * ((long)ldb))]) = im / mag_sq;
            }
        }
        
        // Solve U*X = Y (forward substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double _Complex sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = 0; k < i; k++) {
                    double _Complex aki = a[k + (((long)i) * ((long)lda))];
                    double _Complex bkj = b[k + (((long)j) * ((long)ldb))];
                    double re = ((__real__ aki) * (__real__ bkj)) - ((__imag__ aki) * (__imag__ bkj));
                    double im = ((__imag__ aki) * (__real__ bkj)) + ((__real__ aki) * (__imag__ bkj));
                    (__real__ sum) = (__real__ sum) - re;
                    (__imag__ sum) = (__imag__ sum) - im;
                }
                
                double _Complex aii = a[i + (((long)i) * ((long)lda))];
                double mag_sq = ((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii));
                double re = ((__real__ sum) * (__real__ aii)) + ((__imag__ sum) * (__imag__ aii));
                double im = ((__imag__ sum) * (__real__ aii)) - ((__real__ sum) * (__imag__ aii));
                (__real__ b[i + (((long)j) * ((long)ldb))]) = re / mag_sq;
                (__imag__ b[i + (((long)j) * ((long)ldb))]) = im / mag_sq;
            }
        }
    }
    
    return 0;
}
