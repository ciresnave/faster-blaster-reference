#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * ZHETRI - Compute inverse of Hermitian matrix (complex double precision)
 * Uses pivoting from ZGETRF or Cholesky factorization
 */
int zhetri_ref(const char *uplo, int n, double _Complex *a, int lda, const int *ipiv, double _Complex *work, int *info) {
    if (n < 0) {
        *info = -2;
        return -2;
    }
    if (lda < ((n > 1) ? n : 1)) {
        *info = -4;
        return -4;
    }
    
    *info = 0;
    
    // For upper triangular storage
    if (*uplo == 'U') {
        // Process columns from n-1 down to 0
        for (int j = n - 1; j >= 0; j--) {
            double _Complex ajj = a[j + (((long)j) * ((long)lda))];
            double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
            
            if (mag_sq == 0.0) {
                *info = j + 1;
                return j + 1;
            }
            
            // Compute D^{-1} * A^H for column j
            for (int i = 0; i < j; i++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double inv_re = (__real__ ajj) / mag_sq;
                double inv_im = -((__imag__ ajj) / mag_sq);
                
                double prod_re = ((__real__ aij) * inv_re) - ((__imag__ aij) * inv_im);
                double prod_im = ((__real__ aij) * inv_im) + ((__imag__ aij) * inv_re);
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = prod_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = prod_im;
            }
            
            // Update remaining columns
            for (int i = 0; i < j; i++) {
                for (int k = i + 1; k < j; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double _Complex akj = a[k + (((long)j) * ((long)lda))];
                    
                    double prod_re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (- (__imag__ akj)));
                    double prod_im = ((__real__ aik) * (- (__imag__ akj))) + ((__imag__ aik) * (__real__ akj));
                    
                    (__real__ a[i + (((long)j) * ((long)lda))]) = (__real__ a[i + (((long)j) * ((long)lda))]) - prod_re;
                    (__imag__ a[i + (((long)j) * ((long)lda))]) = (__imag__ a[i + (((long)j) * ((long)lda))]) - prod_im;
                }
            }
            
            // Invert diagonal block
            (__real__ a[j + (((long)j) * ((long)lda))]) = (__real__ ajj) / mag_sq;
            (__imag__ a[j + (((long)j) * ((long)lda))]) = -((__imag__ ajj) / mag_sq);
        }
        
        // Update upper triangle with final inverse
        for (int j = n - 1; j >= 0; j--) {
            for (int i = 0; i < j; i++) {
                for (int k = 0; k < i; k++) {
                    double _Complex aik = a[k + (((long)i) * ((long)lda))];
                    double _Complex aij = a[i + (((long)j) * ((long)lda))];
                    
                    double prod_re = ((__real__ aik) * (__real__ aij)) - ((__imag__ aik) * (- (__imag__ aij)));
                    double prod_im = ((__real__ aik) * (- (__imag__ aij))) + ((__imag__ aik) * (__real__ aij));
                    
                    (__real__ a[k + (((long)j) * ((long)lda))]) = (__real__ a[k + (((long)j) * ((long)lda))]) - prod_re;
                    (__imag__ a[k + (((long)j) * ((long)lda))]) = (__imag__ a[k + (((long)j) * ((long)lda))]) - prod_im;
                }
                
                double _Complex aii = a[i + (((long)i) * ((long)lda))];
                double mag_sq_ii = (__real__ aii) * (__real__ aii) + (__imag__ aii) * (__imag__ aii);
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                
                double div_re = ((__real__ aij) * (__real__ aii) + (__imag__ aij) * (__imag__ aii)) / mag_sq_ii;
                double div_im = ((__imag__ aij) * (__real__ aii) - (__real__ aij) * (__imag__ aii)) / mag_sq_ii;
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = div_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = div_im;
            }
        }
    } else {
        // For lower triangular storage
        // Process columns from 0 to n-1
        for (int j = 0; j < n; j++) {
            double _Complex ajj = a[j + (((long)j) * ((long)lda))];
            double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
            
            if (mag_sq == 0.0) {
                *info = j + 1;
                return j + 1;
            }
            
            // Compute D^{-1} * A^H for column j below diagonal
            for (int i = j + 1; i < n; i++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double inv_re = (__real__ ajj) / mag_sq;
                double inv_im = -((__imag__ ajj) / mag_sq);
                
                double prod_re = ((__real__ aij) * inv_re) - ((__imag__ aij) * inv_im);
                double prod_im = ((__real__ aij) * inv_im) + ((__imag__ aij) * inv_re);
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = prod_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = prod_im;
            }
            
            // Invert diagonal block
            (__real__ a[j + (((long)j) * ((long)lda))]) = (__real__ ajj) / mag_sq;
            (__imag__ a[j + (((long)j) * ((long)lda))]) = -((__imag__ ajj) / mag_sq);
        }
        
        // Update lower triangle with final inverse
        for (int j = 0; j < n; j++) {
            for (int i = j + 1; i < n; i++) {
                for (int k = j + 1; k < i; k++) {
                    double _Complex akj = a[k + (((long)j) * ((long)lda))];
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    
                    double prod_re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (- (__imag__ akj)));
                    double prod_im = ((__real__ aik) * (- (__imag__ akj))) + ((__imag__ aik) * (__real__ akj));
                    
                    (__real__ a[i + (((long)j) * ((long)lda))]) = (__real__ a[i + (((long)j) * ((long)lda))]) - prod_re;
                    (__imag__ a[i + (((long)j) * ((long)lda))]) = (__imag__ a[i + (((long)j) * ((long)lda))]) - prod_im;
                }
                
                double _Complex aii = a[i + (((long)i) * ((long)lda))];
                double mag_sq_ii = (__real__ aii) * (__real__ aii) + (__imag__ aii) * (__imag__ aii);
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                
                double div_re = ((__real__ aij) * (__real__ aii) + (__imag__ aij) * (__imag__ aii)) / mag_sq_ii;
                double div_im = ((__imag__ aij) * (__real__ aii) - (__real__ aij) * (__imag__ aii)) / mag_sq_ii;
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = div_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = div_im;
            }
        }
    }
    
    return 0;
}


