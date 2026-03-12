#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * SLANGE - Compute norm of matrix (single precision)
 *
 * Computes one norm of a general matrix:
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
 *  The norm value
 */
FBR_EXPORT float slange_ref(const char *norm, int m, int n, const float *a, int lda) {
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
                float aij = fabsf(a[i + (((long)j) * ((long)lda))]);
                if (aij > result) {
                    result = aij;
                }
            }
        }
    } else if (*norm == 'O' || *norm == '1') {
        // One-norm: max column sum
        for (int j = 0; j < n; j++) {
            float sum = 0.0F;
            
            for (int i = 0; i < m; i++) {
                sum = sum + fabsf(a[i + (((long)j) * ((long)lda))]);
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
                sum = sum + fabsf(a[i + (((long)j) * ((long)lda))]);
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'F' || *norm == 'E') {
        // Frobenius norm: sqrt of sum of squares
        float scale = 0.0F;
        float sumsq = 1.0F;
        
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                float aij = fabsf(a[i + (((long)j) * ((long)lda))]);
                
                if (aij > scale) {
                    sumsq = 1.0F + (sumsq * (scale / aij) * (scale / aij));
                    scale = aij;
                } else if (aij > 0.0F) {
                    sumsq = sumsq + ((aij / scale) * (aij / scale));
                }
            }
        }
        
        result = scale * sqrtf(sumsq);
    }
    
    return result;
}


