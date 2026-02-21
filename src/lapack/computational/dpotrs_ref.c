#include "../include/complex_math_builtins.h"
/**
 * DPOTRS - Solve system using Cholesky factorization (double precision)
 *
 * Solves A*X = B where A = L*L^T (or U^T*U) from Cholesky factorization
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
int dpotrs_ref(char uplo, int n, const double *a, int lda, double *b, int ldb, int nrhs) {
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
                double sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = 0; k < i; k++) {
                    sum = sum - (a[i + (((long)k) * ((long)lda))] * b[k + (((long)j) * ((long)ldb))]);
                }
                
                b[i + (((long)j) * ((long)ldb))] = sum / a[i + (((long)i) * ((long)lda))];
            }
        }
        
        // Solve L^T*X = Y (back substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = i + 1; k < n; k++) {
                    sum = sum - (a[k + (((long)i) * ((long)lda))] * b[k + (((long)j) * ((long)ldb))]);
                }
                
                b[i + (((long)j) * ((long)ldb))] = sum / a[i + (((long)i) * ((long)lda))];
            }
        }
    } else {
        // Solve U^T*Y = B (back substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = i + 1; k < n; k++) {
                    sum = sum - (a[i + (((long)k) * ((long)lda))] * b[k + (((long)j) * ((long)ldb))]);
                }
                
                b[i + (((long)j) * ((long)ldb))] = sum / a[i + (((long)i) * ((long)lda))];
            }
        }
        
        // Solve U*X = Y (forward substitution)
        for (int j = 0; j < nrhs; j++) {
            for (int i = n - 1; i >= 0; i--) {
                double sum = b[i + (((long)j) * ((long)ldb))];
                
                for (int k = 0; k < i; k++) {
                    sum = sum - (a[k + (((long)i) * ((long)lda))] * b[k + (((long)j) * ((long)ldb))]);
                }
                
                b[i + (((long)j) * ((long)ldb))] = sum / a[i + (((long)i) * ((long)lda))];
            }
        }
    }
    
    return 0;
}


