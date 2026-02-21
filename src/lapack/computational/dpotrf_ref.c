#include "../include/complex_math_builtins.h"
/**
 * DPOTRF - Compute Cholesky factorization of symmetric positive-definite matrix (double precision)
 *
 * Computes the Cholesky factorization A = L*L^T where L is lower triangular
 * Input matrix A is overwritten with L
 *
 * Parameters:
 *  uplo  - 'L' for lower, 'U' for upper factorization
 *  n     - Order of matrix A
 *  a     - Matrix A, dimension (lda, n)
 *  lda   - Leading dimension of A
 *
 * Returns:
 *  0 on success
 *  k > 0 if A is not positive definite (diagonal at position k is not positive)
 */
int dpotrf_ref(char uplo, int n, double *a, int lda) {
    if (uplo != 'L' && uplo != 'U') {
        return -1;  // Invalid uplo
    }
    
    if (n < 0) {
        return -2;  // Invalid n
    }
    
    if (lda < ((n > 1) ? n : 1)) {
        return -4;  // Invalid lda
    }
    
    if (n == 0) {
        return 0;
    }
    
    if (uplo == 'L') {
        // Lower triangular Cholesky: A = L*L^T
        for (int j = 0; j < n; j++) {
            // Compute A[j,j] = sqrt(A[j,j] - sum(A[j,k]^2 for k=0..j-1))
            double diag = a[j + (((long)j) * ((long)lda))];
            
            for (int k = 0; k < j; k++) {
                double ajk = a[j + (((long)k) * ((long)lda))];
                diag = diag - (ajk * ajk);
            }
            
            if (diag <= 0.0) {
                return j + 1;  // Not positive definite
            }
            
            double ljj = sqrt(diag);
            a[j + (((long)j) * ((long)lda))] = ljj;
            
            // Compute A[i,j] = (A[i,j] - sum(A[i,k] * A[j,k] for k=0..j-1)) / A[j,j]
            // for i = j+1 .. n-1
            for (int i = j + 1; i < n; i++) {
                double aij = a[i + (((long)j) * ((long)lda))];
                
                for (int k = 0; k < j; k++) {
                    double aik = a[i + (((long)k) * ((long)lda))];
                    double ajk = a[j + (((long)k) * ((long)lda))];
                    aij = aij - (aik * ajk);
                }
                
                a[i + (((long)j) * ((long)lda))] = aij / ljj;
            }
        }
    } else {
        // Upper triangular Cholesky: A = U^T*U
        for (int j = 0; j < n; j++) {
            // Compute A[j,j] = sqrt(A[j,j] - sum(A[k,j]^2 for k=0..j-1))
            double diag = a[j + (((long)j) * ((long)lda))];
            
            for (int k = 0; k < j; k++) {
                double akj = a[k + (((long)j) * ((long)lda))];
                diag = diag - (akj * akj);
            }
            
            if (diag <= 0.0) {
                return j + 1;  // Not positive definite
            }
            
            double ujj = sqrt(diag);
            a[j + (((long)j) * ((long)lda))] = ujj;
            
            // Compute A[j,i] = (A[j,i] - sum(A[k,j] * A[k,i] for k=0..j-1)) / A[j,j]
            // for i = j+1 .. n-1
            for (int i = j + 1; i < n; i++) {
                double aji = a[j + (((long)i) * ((long)lda))];
                
                for (int k = 0; k < j; k++) {
                    double akj = a[k + (((long)j) * ((long)lda))];
                    double aki = a[k + (((long)i) * ((long)lda))];
                    aji = aji - (akj * aki);
                }
                
                a[j + (((long)i) * ((long)lda))] = aji / ujj;
            }
        }
    }
    
    return 0;
}


