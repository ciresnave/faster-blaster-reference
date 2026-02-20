#include "../../../include/complex_math_builtins.h"
#include <math.h>

/**
 * ZPOTRF - Compute Cholesky factorization of Hermitian positive-definite matrix (double complex)
 *
 * Computes the Cholesky factorization A = L*L^H where L is lower triangular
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
 *  k > 0 if A is not positive definite (real part of diagonal at position k is not positive)
 */
int zpotrf_ref(char uplo, int n, double _Complex *a, int lda) {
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
        // Lower triangular Cholesky: A = L*L^H
        for (int j = 0; j < n; j++) {
            // Compute diagonal: A[j,j] = sqrt(A[j,j] - sum(A[j,k] * conj(A[j,k]) for k=0..j-1))
            double _Complex ajj = a[j + (((long)j) * ((long)lda))];
            double diag = (__real__ ajj);
            
            for (int k = 0; k < j; k++) {
                double _Complex ajk = a[j + (((long)k) * ((long)lda))];
                double prod_re = ((__real__ ajk) * (__real__ ajk)) + ((__imag__ ajk) * (__imag__ ajk));
                diag = diag - prod_re;
            }
            
            if (diag <= 0.0) {
                return j + 1;  // Not positive definite
            }
            
            double ljj = sqrt(diag);
            a[j + (((long)j) * ((long)lda))] = ljj;
            
            // Compute below-diagonal: A[i,j] = (A[i,j] - sum(A[i,k] * conj(A[j,k]) for k=0..j-1)) / A[j,j]
            for (int i = j + 1; i < n; i++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                
                for (int k = 0; k < j; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double _Complex ajk = a[j + (((long)k) * ((long)lda))];
                    double re = ((__real__ aik) * (__real__ ajk)) + ((__imag__ aik) * (__imag__ ajk));
                    double im = ((__imag__ aik) * (__real__ ajk)) - ((__real__ aik) * (__imag__ ajk));
                    (__real__ aij) = (__real__ aij) - re;
                    (__imag__ aij) = (__imag__ aij) - im;
                }
                
                a[i + (((long)j) * ((long)lda))] = aij / ljj;
            }
        }
    } else {
        // Upper triangular Cholesky: A = U^H*U
        for (int j = 0; j < n; j++) {
            // Compute diagonal: A[j,j] = sqrt(A[j,j] - sum(A[k,j] * conj(A[k,j]) for k=0..j-1))
            double _Complex ajj = a[j + (((long)j) * ((long)lda))];
            double diag = (__real__ ajj);
            
            for (int k = 0; k < j; k++) {
                double _Complex akj = a[k + (((long)j) * ((long)lda))];
                double prod_re = ((__real__ akj) * (__real__ akj)) + ((__imag__ akj) * (__imag__ akj));
                diag = diag - prod_re;
            }
            
            if (diag <= 0.0) {
                return j + 1;  // Not positive definite
            }
            
            double ujj = sqrt(diag);
            a[j + (((long)j) * ((long)lda))] = ujj;
            
            // Compute to the right: A[j,i] = (A[j,i] - sum(A[k,j] * conj(A[k,i]) for k=0..j-1)) / A[j,j]
            for (int i = j + 1; i < n; i++) {
                double _Complex aji = a[j + (((long)i) * ((long)lda))];
                
                for (int k = 0; k < j; k++) {
                    double _Complex akj = a[k + (((long)j) * ((long)lda))];
                    double _Complex aki = a[k + (((long)i) * ((long)lda))];
                    double re = ((__real__ akj) * (__real__ aki)) + ((__imag__ akj) * (__imag__ aki));
                    double im = ((__imag__ akj) * (__real__ aki)) - ((__real__ akj) * (__imag__ aki));
                    (__real__ aji) = (__real__ aji) - re;
                    (__imag__ aji) = (__imag__ aji) - im;
                }
                
                a[j + (((long)i) * ((long)lda))] = aji / ujj;
            }
        }
    }
    
    return 0;
}
