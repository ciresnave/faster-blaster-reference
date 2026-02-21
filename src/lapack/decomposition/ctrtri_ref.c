#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * CTRTRI - Compute inverse of triangular matrix (complex single precision)
 */
int ctrtri_ref(const char *uplo, const char *diag, int n, float _Complex *a, int lda) {
    if (n < 0) return -3;
    if (lda < ((n > 1) ? n : 1)) return -5;
    
    if (*diag == 'N') {
        for (int i = 0; i < n; i++) {
            float _Complex ajj = a[i + (((long)i) * ((long)lda))];
            float mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
            if (mag_sq == 0.0f) {
                return i + 1;
            }
        }
    }
    
    if (*uplo == 'U') {
        for (int j = n - 1; j >= 0; j--) {
            float _Complex ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                float mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                float inv_re = (__real__ ajj) / mag_sq;
                float inv_im = -((__imag__ ajj) / mag_sq);
                (__real__ a[j + (((long)j) * ((long)lda))]) = inv_re;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = inv_im;
            } else {
                (__real__ a[j + (((long)j) * ((long)lda))]) = 1.0f;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = 0.0f;
            }
            
            for (int i = 0; i < j; i++) {
                float sum_re = 0.0f;
                float sum_im = 0.0f;
                
                for (int k = i + 1; k <= j; k++) {
                    float _Complex aik = a[i + (((long)k) * ((long)lda))];
                    float _Complex akj = a[k + (((long)j) * ((long)lda))];
                    
                    float prod_re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (__imag__ akj));
                    float prod_im = ((__real__ aik) * (__imag__ akj)) + ((__imag__ aik) * (__real__ akj));
                    
                    sum_re = sum_re + prod_re;
                    sum_im = sum_im + prod_im;
                }
                
                float mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                float neg_sum_re = -sum_re;
                float neg_sum_im = -sum_im;
                
                float res_re = ((neg_sum_re) * (__real__ ajj) + (neg_sum_im) * (__imag__ ajj)) / mag_sq;
                float res_im = ((neg_sum_im) * (__real__ ajj) - (neg_sum_re) * (__imag__ ajj)) / mag_sq;
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = res_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = res_im;
            }
        }
    } else {
        for (int j = 0; j < n; j++) {
            float _Complex ajj = a[j + (((long)j) * ((long)lda))];
            
            if (*diag == 'N') {
                float mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                float inv_re = (__real__ ajj) / mag_sq;
                float inv_im = -((__imag__ ajj) / mag_sq);
                (__real__ a[j + (((long)j) * ((long)lda))]) = inv_re;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = inv_im;
            } else {
                (__real__ a[j + (((long)j) * ((long)lda))]) = 1.0f;
                (__imag__ a[j + (((long)j) * ((long)lda))]) = 0.0f;
            }
            
            for (int i = j + 1; i < n; i++) {
                float sum_re = 0.0f;
                float sum_im = 0.0f;
                
                for (int k = j; k < i; k++) {
                    float _Complex aik = a[i + (((long)k) * ((long)lda))];
                    float _Complex akj = a[k + (((long)j) * ((long)lda))];
                    
                    float prod_re = ((__real__ aik) * (__real__ akj)) - ((__imag__ aik) * (__imag__ akj));
                    float prod_im = ((__real__ aik) * (__imag__ akj)) + ((__imag__ aik) * (__real__ akj));
                    
                    sum_re = sum_re + prod_re;
                    sum_im = sum_im + prod_im;
                }
                
                float mag_sq = (__real__ ajj) * (__real__ ajj) + (__imag__ ajj) * (__imag__ ajj);
                float neg_sum_re = -sum_re;
                float neg_sum_im = -sum_im;
                
                float res_re = ((neg_sum_re) * (__real__ ajj) + (neg_sum_im) * (__imag__ ajj)) / mag_sq;
                float res_im = ((neg_sum_im) * (__real__ ajj) - (neg_sum_re) * (__imag__ ajj)) / mag_sq;
                
                (__real__ a[i + (((long)j) * ((long)lda))]) = res_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = res_im;
            }
        }
    }
    
    return 0;
}


