#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

/**
 * ZLANGE - Compute norm of matrix (double complex)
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
FBR_EXPORT double zlange_ref(const char *norm, int m, int n, const double _Complex *a, int lda) {
    if (m < 0 || n < 0) {
        return -1.0;
    }
    
    if (lda < ((m > 1) ? m : 1)) {
        return -1.0;
    }
    
    double result = 0.0;
    
    if (*norm == 'M') {
        // Maximum absolute value
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double mag = sqrt(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                if (mag > result) {
                    result = mag;
                }
            }
        }
    } else if (*norm == 'O' || *norm == '1') {
        // One-norm: max column sum
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            
            for (int i = 0; i < m; i++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double mag = sqrt(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                sum = sum + mag;
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'I') {
        // Infinity norm: max row sum
        for (int i = 0; i < m; i++) {
            double sum = 0.0;
            
            for (int j = 0; j < n; j++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double mag = sqrt(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                sum = sum + mag;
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
            for (int i = 0; i < m; i++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double mag = sqrt(((__real__ aij) * (__real__ aij)) + ((__imag__ aij) * (__imag__ aij)));
                
                if (mag > scale) {
                    sumsq = 1.0 + (sumsq * (scale / mag) * (scale / mag));
                    scale = mag;
                } else if (mag > 0.0) {
                    sumsq = sumsq + ((mag / scale) * (mag / scale));
                }
            }
        }
        
        result = scale * sqrt(sumsq);
    }
    
    return result;
}

