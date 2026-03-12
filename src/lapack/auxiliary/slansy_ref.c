#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * SLANSY - Compute norm of symmetric matrix (single precision)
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
FBR_EXPORT float slansy_ref(const char *norm, const char *uplo, int n, const float *a, int lda) {
    if (n < 0 || lda < ((n > 1) ? n : 1)) {
        return -1.0f;
    }
    
    float result = 0.0f;
    
    if (*norm == 'M') {
        // Maximum absolute value
        for (int j = 0; j < n; j++) {
            if (*uplo == 'U') {
                // Upper triangle
                for (int i = 0; i <= j; i++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    if (mag > result) {
                        result = mag;
                    }
                }
            } else {
                // Lower triangle
                for (int i = j; i < n; i++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    if (mag > result) {
                        result = mag;
                    }
                }
            }
        }
    } else if (*norm == 'O' || *norm == '1') {
        // One-norm: max column sum
        for (int j = 0; j < n; j++) {
            float sum = 0.0f;
            
            if (*uplo == 'U') {
                // Upper: add column j from row 0..j
                for (int i = 0; i <= j; i++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in column j appear in row j
                for (int k = j + 1; k < n; k++) {
                    float akj = a[j + (((long)k) * ((long)lda))];
                    float mag = (akj < 0.0f) ? (-akj) : akj;
                    sum = sum + mag;
                }
            } else {
                // Lower: add column j from row j..n-1
                for (int i = j; i < n; i++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in column j appear in row j
                for (int k = 0; k < j; k++) {
                    float akj = a[j + (((long)k) * ((long)lda))];
                    float mag = (akj < 0.0f) ? (-akj) : akj;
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
            float sum = 0.0f;
            
            if (*uplo == 'U') {
                // Upper: row i has elements from col i..n-1
                for (int j = i; j < n; j++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in row i appear in col i
                for (int k = 0; k < i; k++) {
                    float aik = a[k + (((long)i) * ((long)lda))];
                    float mag = (aik < 0.0f) ? (-aik) : aik;
                    sum = sum + mag;
                }
            } else {
                // Lower: row i has elements from col 0..i
                for (int j = 0; j <= i; j++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    sum = sum + mag;
                }
                // Off-diagonal elements in row i appear in col i
                for (int k = i + 1; k < n; k++) {
                    float aik = a[k + (((long)i) * ((long)lda))];
                    float mag = (aik < 0.0f) ? (-aik) : aik;
                    sum = sum + mag;
                }
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'F' || *norm == 'E') {
        // Frobenius norm: sqrt of sum of squared magnitudes
        float scale = 0.0f;
        float sumsq = 1.0f;
        
        for (int j = 0; j < n; j++) {
            if (*uplo == 'U') {
                // Upper triangle
                for (int i = 0; i <= j; i++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    
                    if (i != j) {
                        mag = mag * 1.41421356f;  // sqrt(2) for off-diagonals
                    }
                    
                    if (mag > scale) {
                        sumsq = 1.0f + (sumsq * (scale / mag) * (scale / mag));
                        scale = mag;
                    } else if (mag > 0.0f) {
                        sumsq = sumsq + ((mag / scale) * (mag / scale));
                    }
                }
            } else {
                // Lower triangle
                for (int i = j; i < n; i++) {
                    float aij = a[i + (((long)j) * ((long)lda))];
                    float mag = (aij < 0.0f) ? (-aij) : aij;
                    
                    if (i != j) {
                        mag = mag * 1.41421356f;  // sqrt(2) for off-diagonals
                    }
                    
                    if (mag > scale) {
                        sumsq = 1.0f + (sumsq * (scale / mag) * (scale / mag));
                        scale = mag;
                    } else if (mag > 0.0f) {
                        sumsq = sumsq + ((mag / scale) * (mag / scale));
                    }
                }
            }
        }
        
        result = scale * sqrtf(sumsq);
    }
    
    return result;
}


