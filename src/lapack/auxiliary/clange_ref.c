#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/**
 * CLANGE - Compute norm of matrix (single complex)
 *
 * Computes one norm of a general complex matrix:
 *  'M' - Max absolute value
 *  'O','1' - One-norm (maximum column sum)
 *  'I' - Infinity norm (maximum row sum)
 *  'F','E' - Frobenius norm
 *
 * Parameters:
 *  norm  - Norm type ('M', 'O', '1', 'I', 'F', 'E')
 *  m     - Number of rows
 *  n     - Number of columns
 *  a     - Matrix A, dimension (lda, n)
 *  lda   - Leading dimension of A
 *
 * Returns:
 *  The norm value (always real)
 */
FBR_EXPORT float clange_ref(const char *norm, int m, int n, const float _Complex *a, int lda) {
    if (m < 0 || n < 0) {
        return -1.0F;
    }
    
    if (lda < ((m > 1) ? m : 1)) {
        return -1.0F;
    }
    
    float result = 0.0F;
    
    if (*norm == 'M') {
        // Maximum absolute value
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                float mag = sqrtf(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                if (mag > result) {
                    result = mag;
                }
            }
        }
    } else if (*norm == 'O' || *norm == '1') {
        // One-norm: max column sum
        for (int j = 0; j < n; j++) {
            float sum = 0.0F;
            
            for (int i = 0; i < m; i++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                float mag = sqrtf(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                sum = sum + mag;
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'I') {
        // Infinity norm: max row sum
        for (int i = 0; i < m; i++) {
            float sum = 0.0F;
            
            for (int j = 0; j < n; j++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                float mag = sqrtf(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                sum = sum + mag;
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'F' || *norm == 'E') {
        // Frobenius norm: sqrt of sum of squared magnitudes
        float scale = 0.0F;
        float sumsq = 1.0F;
        
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                float _Complex aij = a[i + (((long)j) * ((long)lda))];
                float mag = sqrtf(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                
                if (mag > scale) {
                    sumsq = 1.0F + (sumsq * (scale / mag) * (scale / mag));
                    scale = mag;
                } else if (mag > 0.0F) {
                    sumsq = sumsq + ((mag / scale) * (mag / scale));
                }
            }
        }
        
        result = scale * sqrtf(sumsq);
    }
    
    return result;
}

