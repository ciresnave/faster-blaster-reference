#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DLANGE - Compute norm of matrix (double precision)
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
FBR_EXPORT double dlange_ref(const char *norm, int m, int n, const double *a, int lda) {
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
                double aij = fabs(a[i + (((long)j) * ((long)lda))]);
                if (aij > result) {
                    result = aij;
                }
            }
        }
    } else if (*norm == 'O' || *norm == '1') {
        // One-norm: max column sum
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            
            for (int i = 0; i < m; i++) {
                sum = sum + fabs(a[i + (((long)j) * ((long)lda))]);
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
                sum = sum + fabs(a[i + (((long)j) * ((long)lda))]);
            }
            
            if (sum > result) {
                result = sum;
            }
        }
    } else if (*norm == 'F' || *norm == 'E') {
        // Frobenius norm: sqrt of sum of squares
        double scale = 0.0;
        double sumsq = 1.0;
        
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < m; i++) {
                double aij = fabs(a[i + (((long)j) * ((long)lda))]);
                
                if (aij > scale) {
                    sumsq = 1.0 + (sumsq * (scale / aij) * (scale / aij));
                    scale = aij;
                } else if (aij > 0.0) {
                    sumsq = sumsq + ((aij / scale) * (aij / scale));
                }
            }
        }
        
        result = scale * sqrt(sumsq);
    }
    
    return result;
}


