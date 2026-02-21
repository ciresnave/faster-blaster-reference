#include "../include/complex_math_builtins.h"
/**
 * DSYTRI - Compute inverse of symmetric matrix (double precision)
 * Uses pivoting from DGETRF or Cholesky factorization
 */
int dsytri_ref(const char *uplo, int n, double *a, int lda, const int *ipiv, double *work, int *info) {
    if (n < 0) {
        *info = -2;
        return -2;
    }
    if (lda < ((n > 1) ? n : 1)) {
        *info = -4;
        return -4;
    }
    
    *info = 0;
    
    // For upper triangular storage
    if (*uplo == 'U') {
        // Process columns from n-1 down to 0
        for (int j = n - 1; j >= 0; j--) {
            double ajj = a[j + (((long)j) * ((long)lda))];
            
            if (ajj == 0.0) {
                *info = j + 1;
                return j + 1;
            }
            
            // Compute D^{-1} * A^T for column j
            for (int i = 0; i < j; i++) {
                a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] / ajj;
            }
            
            // Update remaining columns
            for (int i = 0; i < j; i++) {
                for (int k = i + 1; k < j; k++) {
                    a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] - 
                        (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
            }
            
            // Invert diagonal block
            a[j + (((long)j) * ((long)lda))] = 1.0 / ajj;
        }
        
        // Update upper triangle with final inverse
        for (int j = n - 1; j >= 0; j--) {
            for (int i = 0; i < j; i++) {
                for (int k = 0; k < i; k++) {
                    a[k + (((long)j) * ((long)lda))] = a[k + (((long)j) * ((long)lda))] - 
                        (a[k + (((long)i) * ((long)lda))] * a[i + (((long)j) * ((long)lda))]);
                }
                a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] / 
                    a[i + (((long)i) * ((long)lda))];
            }
        }
    } else {
        // For lower triangular storage
        // Process columns from 0 to n-1
        for (int j = 0; j < n; j++) {
            double ajj = a[j + (((long)j) * ((long)lda))];
            
            if (ajj == 0.0) {
                *info = j + 1;
                return j + 1;
            }
            
            // Compute D^{-1} * A^T for column j
            for (int i = j + 1; i < n; i++) {
                a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] / ajj;
            }
            
            // Update remaining columns
            for (int i = j + 1; i < n; i++) {
                for (int k = j; k < i; k++) {
                    a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] - 
                        (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
            }
            
            // Invert diagonal block
            a[j + (((long)j) * ((long)lda))] = 1.0 / ajj;
        }
        
        // Update lower triangle with final inverse
        for (int j = 0; j < n; j++) {
            for (int i = j + 1; i < n; i++) {
                for (int k = j + 1; k < i; k++) {
                    a[k + (((long)j) * ((long)lda))] = a[k + (((long)j) * ((long)lda))] - 
                        (a[k + (((long)i) * ((long)lda))] * a[i + (((long)j) * ((long)lda))]);
                }
                a[i + (((long)j) * ((long)lda))] = a[i + (((long)j) * ((long)lda))] / 
                    a[i + (((long)i) * ((long)lda))];
            }
        }
    }
    
    return 0;
}


