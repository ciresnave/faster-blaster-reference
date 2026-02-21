#include "../include/complex_math_builtins.h"
/**
 * STRTRI - Compute inverse of triangular matrix (single precision)
 *
 * Computes A^(-1) where A is triangular
 *
 * Parameters:
 *  uplo  - 'U'=upper, 'L'=lower
 *  diag  - 'N'=non-unit, 'U'=unit diagonal
 *  n     - Size of matrix
 *  a     - Triangular matrix (lda, n), overwritten with inverse
 *  lda   - Leading dimension of a
 *
 * Returns:
 *  0 if successful, >0 if singular, <0 if invalid input
 */
int strtri_ref(const char *uplo, const char *diag, int n, float *a, int lda) {
    if (n < 0) return -3;
    if (lda < ((n > 1) ? n : 1)) return -5;
    
    // Check for singularity (if non-unit diagonal)
    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            if (a[i + (((long)i) * ((long)lda))] == 0.0f) {
                return i + 1;
            }
        }
    }
    
    if (*uplo == 'U') {
        // Upper triangular: invert from bottom-right
        for (int j = n - 1; j >= 0; j--) {
            float ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                a[j + (((long)j) * ((long)lda))] = 1.0f / ajj;
            } else {
                a[j + (((long)j) * ((long)lda))] = 1.0f;
            }
            
            // Zero out column j above diagonal
            for (int i = 0; i < j; i++) {
                float sum = 0.0f;
                for (int k = i + 1; k <= j; k++) {
                    sum = sum + (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                a[i + (((long)j) * ((long)lda))] = -sum / ajj;
            }
        }
    } else {
        // Lower triangular: invert from top-left
        for (int j = 0; j < n; j++) {
            float ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                a[j + (((long)j) * ((long)lda))] = 1.0f / ajj;
            } else {
                a[j + (((long)j) * ((long)lda))] = 1.0f;
            }
            
            // Zero out column j below diagonal
            for (int i = j + 1; i < n; i++) {
                float sum = 0.0f;
                for (int k = j; k < i; k++) {
                    sum = sum + (a[i + (((long)k) * ((long)lda))] * a[k + (((long)j) * ((long)lda))]);
                }
                a[i + (((long)j) * ((long)lda))] = -sum / ajj;
            }
        }
    }
    
    return 0;
}


