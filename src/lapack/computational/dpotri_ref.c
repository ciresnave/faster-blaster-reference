#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DPOTRI - Compute matrix inverse from Cholesky factorization (double precision)
 *
 * Computes A^(-1) using Cholesky factorization A = L*L^T
 * L is assumed to be in lower triangular part of input matrix
 *
 * Parameters:
 *  uplo  - 'L' for lower, 'U' for upper
 *  n     - Order of matrix A
 *  a     - Cholesky factor (L or U), dimension (lda, n)
 *  lda   - Leading dimension of A
 *
 * Returns:
 *  0 on success
 *  k > 0 if A is singular
 */
FBR_EXPORT int dpotri_ref(char uplo, int n, double *a, int lda) {
    if (uplo != 'L' && uplo != 'U') {
        return -1;
    }
    
    if (n < 0) {
        return -2;
    }
    
    if (lda < ((n > 1) ? n : 1)) {
        return -4;
    }
    
    if (n == 0) {
        return 0;
    }
    
    if (uplo == 'L') {
        // Invert lower triangular L in-place
        for (int j = 0; j < n; j++) {
            double ljj = a[j + (((long)j) * ((long)lda))];
            if (ljj == 0.0) {
                return j + 1;  // Singular matrix
            }
            
            // L[j,j] = 1 / L[j,j]
            a[j + (((long)j) * ((long)lda))] = 1.0 / ljj;
            
            // Update A[i,j] for i > j: A[i,j] -= sum(A[i,k] * A[k,j] for k=j+1..i-1) / A[j,j]
            for (int i = j + 1; i < n; i++) {
                double aij = a[i + (((long)j) * ((long)lda))];
                
                for (int k = j + 1; k <= i - 1; k++) {
                    aij = aij - (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                
                a[i + (((long)j) * ((long)lda))] = -(aij / a[j + (((long)j) * ((long)lda))]);
            }
        }
        
        // Now compute A = L^(-T) * L^(-1) and store in lower triangle
        // A[i,j] for i >= j: A[i,j] = L^(-T)[i,k] * L^(-1)[k,j] summed over k
        for (int j = 0; j < n; j++) {
            for (int i = j; i < n; i++) {
                double sum = 0.0;
                
                for (int k = i; k < n; k++) {
                    sum = sum + (a[k + (((long)i) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                
                a[i + (((long)j) * ((long)lda))] = sum;
            }
        }
    } else {
        // Invert upper triangular U in-place
        for (int j = n - 1; j >= 0; j--) {
            double ujj = a[j + (((long)j) * ((long)lda))];
            if (ujj == 0.0) {
                return j + 1;  // Singular matrix
            }
            
            // U[j,j] = 1 / U[j,j]
            a[j + (((long)j) * ((long)lda))] = 1.0 / ujj;
            
            // Update A[j,i] for i > j
            for (int i = j + 1; i < n; i++) {
                double aji = a[j + (((long)i) * ((long)lda))];
                
                for (int k = j + 1; k <= i - 1; k++) {
                    aji = aji - (a[j + (((long)k) * ((long)lda))] * a[k + (((long)i) * ((long)lda))]);
                }
                
                a[j + (((long)i) * ((long)lda))] = -(aji / a[j + (((long)j) * ((long)lda))]);
            }
        }
        
        // Now compute A = U^(-1) * U^(-T) and store in upper triangle
        for (int j = 0; j < n; j++) {
            for (int i = 0; i <= j; i++) {
                double sum = 0.0;
                
                for (int k = 0; k <= i; k++) {
                    sum = sum + (a[k + (((long)i) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                
                a[i + (((long)j) * ((long)lda))] = sum;
            }
        }
    }
    
    return 0;
}


