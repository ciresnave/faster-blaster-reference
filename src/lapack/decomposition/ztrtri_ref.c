#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * ZTRTRI - Compute inverse of triangular matrix (complex double precision)
 */
int ztrtri_ref(const char *uplo, const char *diag, int n, double _Complex *a, int lda) {
    if (n < 0) return -3;
    if (lda < ((n > 1) ? n : 1)) return -5;
    
    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            double _Complex ajj = a[i + (((long)i) * ((long)lda))];
            double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
            if (mag_sq == 0.0) {
                return i + 1;
            }
        }
    }
    
    if (*uplo == 'U') {
        for (int j = n - 1; j >= 0; j--) {
            double _Complex ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                double inv_re = (__real__ ajj) / mag_sq;
                double inv_im = -((__imag__ ajj) / mag_sq);
                (__real__ a[j + (((long)j) * ((long)lda))]) = inv_re;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = inv_im;
            } else {
                (__real__ a[j + (((long)j) * ((long)lda))]) = 1.0;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = 0.0;
            }
            
            for (int i = 0; i < j; i++) {
                double sum_re = 0.0;
                double sum_im = 0.0;
                
                for (int k = i + 1; k <= j; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double _Complex akj = a[k + (((long)j) * ((long)lda))];
                    
                    double prod_re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (__imag__ akj));
                    double prod_im = ((__real__ aik) * (__imag__ akj)) + ((__imag__ aik) * (__real__ akj));
                    
                    sum_re = sum_re + prod_re;
                    sum_im = sum_im + prod_im;
                }
                
                double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                double neg_sum_re = -sum_re;
                double neg_sum_im = -sum_im;
                
                double res_re = ((neg_sum_re) * (__real__ ajj) + (neg_sum_im) * (__imag__ ajj)) / mag_sq;
                double res_im = ((neg_sum_im) * (__real__ ajj) - (neg_sum_re) * (__imag__ ajj)) / mag_sq;
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = res_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = res_im;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            double _Complex ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                double inv_re = (__real__ ajj) / mag_sq;
                double inv_im = -((__imag__ ajj) / mag_sq);
                (__real__ a[j + (((long)j) * ((long)lda))]) = inv_re;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = inv_im;
            } else {
                (__real__ a[j + (((long)j) * ((long)lda))]) = 1.0;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = 0.0;
            }
            
            for (int i = j + 1; i < n; i++) {
                double sum_re = 0.0;
                double sum_im = 0.0;
                
                for (int k = j; k < i; k++) {
                    double _Complex aik = a[i + (((long)k) * ((long)lda))];
                    double _Complex akj = a[k + (((long)j) * ((long)lda))];
                    
                    double prod_re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (__imag__ akj));
                    double prod_im = ((__real__ aik) * (__imag__ akj)) + ((__imag__ aik) * (__real__ akj));
                    
                    sum_re = sum_re + prod_re;
                    sum_im = sum_im + prod_im;
                }
                
                double mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                double neg_sum_re = -sum_re;
                double neg_sum_im = -sum_im;
                
                double res_re = ((neg_sum_re) * (__real__ ajj) + (neg_sum_im) * (__imag__ ajj)) / mag_sq;
                double res_im = ((neg_sum_im) * (__real__ ajj) - (neg_sum_re) * (__imag__ ajj)) / mag_sq;
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = res_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = res_im;
            }
        }
    }
    
    return 0;
}


