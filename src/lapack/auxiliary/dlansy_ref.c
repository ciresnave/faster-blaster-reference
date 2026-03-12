#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DLANSY - Compute norm of symmetric matrix (double precision)
 *
 * Computes one norm of a symmetric matrix:
 *  'M' - Max absolute value
 *  'O','1' - One-norm (maximum column sum)
 *  'I' - Infinity norm (maximum row sum)
 *  'F','E' - Frobenius norm
 *
 * Parameters:
 *  norm  - Norm type ('M', 'O', '1', 'I', 'F', 'E')
 *  uplo  - Storage triangle ('U' - upper, 'L' - lower)
 *  n     - Size of matrix
 *  a     - Matrix A, dimension (lda, n)
 *  lda   - Leading dimension of A
 *
 * Returns:
 *  The norm value
 */
FBR_EXPORT double dlansy_ref(const char *norm, const char *uplo, int n, const double *a, int lda) {
    if (n < 0 || lda < ((n > 1) ? n : 1)) {
        return -1.0;
    }
    
    double result = 0.0;
    
    if (*norm == 'M') {
        // Maximum absolute value
        for (int j = 0; j < n; j++) {
            if (*uplo == 'U') {
                // Upper triangle
                for (int i = 0; i <= j; i++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    if (mag > result) {
                        result = mag;
                    }
                }
            } else {
                // Lower triangle
                for (int i = j; i < n; i++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    if (mag > result) {
                        result = mag;
                    }
                }
            }
        }
    } else if (*norm == 'O' || *norm == '1') {
        // One-norm: max column sum
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            
            if (*uplo == 'U') {
                // Upper: add column j from row 0..j
                for (int i = 0; i <= j; i++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in column j appear in row j
                for (int k = j + 1; k < n; k++) {
                    double akj = a[j + (((long)k) * ((long)lda))];
                    double mag = (akj < 0.0) ? (-akj) : akj;
                    sum = sum + mag;
                }
            } else {
                // Lower: add column j from row j..n-1
                for (int i = j; i < n; i++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in column j appear in row j
                for (int k = 0; k < j; k++) {
                    double akj = a[j + (((long)k) * ((long)lda))];
                    double mag = (akj < 0.0) ? (-akj) : akj;
                    sum = sum + mag;
                }
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'I') {
        // Infinity norm: max row sum
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            
            if (*uplo == 'U') {
                // Upper: row i has elements from col i..n-1
                for (int j = i; j < n; j++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in row i appear in col i
                for (int k = 0; k < i; k++) {
                    double aik = a[k + (((long)i) * ((long)lda))];
                    double mag = (aik < 0.0) ? (-aik) : aik;
                    sum = sum + mag;
                }
            } else {
                // Lower: row i has elements from col 0..i
                for (int j = 0; j <= i; j++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in row i appear in col i
                for (int k = i + 1; k < n; k++) {
                    double aik = a[k + (((long)i) * ((long)lda))];
                    double mag = (aik < 0.0) ? (-aik) : aik;
                    sum = sum + mag;
                }
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'F' || *norm == 'E') {
        // Frobenius norm: sqrt of sum of squared magnitudes
        double scale = 0.0;
        double sumsq = 1.0;
        
        for (int j = 0; j < n; j++) {
            if (*uplo == 'U') {
                // Upper triangle
                for (int i = 0; i <= j; i++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    
                    if (i != j) {
                        mag = mag * 1.41421356237;  // sqrt(2) for off-diagonals
                    }
                    
                    if (mag > scale) {
                        sumsq = 1.0 + (sumsq * (scale / mag) * (scale / mag));
                        scale = mag;
                    } else if (mag > 0.0) {
                        sumsq = sumsq + ((mag / scale) * (mag / scale));
                    }
                }
            } else {
                // Lower triangle
                for (int i = j; i < n; i++) {
                    double aij = a[i + (((long)j) * ((long)lda))];
                    double mag = (aij < 0.0) ? (-aij) : aij;
                    
                    if (i != j) {
                        mag = mag * 1.41421356237;  // sqrt(2) for off-diagonals
                    }
                    
                    if (mag > scale) {
                        sumsq = 1.0 + (sumsq * (scale / mag) * (scale / mag));
                        scale = mag;
                    } else if (mag > 0.0) {
                        sumsq = sumsq + ((mag / scale) * (mag / scale));
                    }
                }
            }
        }
        
        result = scale * sqrt(sumsq);
    }
    
    return result;
}


