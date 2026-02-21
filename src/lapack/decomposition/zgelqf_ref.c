#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * ZGELQF - LQ factorization of rectangular matrix (complex double precision)
 * Computes A = L*Q where L is lower trapezoidal and Q is unitary
 */
int zgelqf_ref(int m, int n, double _Complex *a, int lda, double _Complex *tau, double _Complex *work, int lwork, int *info) {
    if (m < 0) {
        *info = -1;
        return -1;
    }
    if (n < 0) {
        *info = -2;
        return -2;
    }
    if (lda < ((m > 1) ? m : 1)) {
        *info = -4;
        return -4;
    }
    
    *info = 0;
    int k = ((m < n) ? m : n);
    
    // LQ factorization: process rows from top to bottom
    for (int i = 0; i < k; i++) {
        // Householder reflection on row i (complex version)
        double norm = 0.0;
        for (int j = i; j < n; j++) {
            double re = __real__ a[i + (((long)j) * ((long)lda))];
            double im = __imag__ a[i + (((long)j) * ((long)lda))];
            norm = norm + (re * re) + (im * im);
        }
        norm = sqrt(norm);
        
        if (norm == 0.0) {
            (__real__ tau[i]) = 0.0;
            (__imag__ tau[i]) = 0.0;
        } else {
            double _Complex aii = a[i + (((long)i) * ((long)lda))];
            double aii_mag_sq = ((__real__ aii) * (__real__ aii)) + ((__imag__ aii) * (__imag__ aii));
            double aii_mag = sqrt(aii_mag_sq);
            
            double _Complex sign_factor = aii / (aii_mag + 1e-15);
            double _Complex alpha = -sign_factor * norm;
            
            double alpha_mag_sq = ((__real__ alpha) * (__real__ alpha)) + ((__imag__ alpha) * (__imag__ alpha));
            double denom = ((__real__ aii) * (__real__ alpha)) + ((__imag__ aii) * (__imag__ alpha)) - alpha_mag_sq;
            
            (__real__ tau[i]) = ((__real__ alpha) - (__real__ aii)) / (denom + 1e-15);
            (__imag__ tau[i]) = ((__imag__ alpha) - (__imag__ aii)) / (denom + 1e-15);
            
            // Normalize Householder vector
            a[i + (((long)i) * ((long)lda))] = alpha;
            for (int j = i + 1; j < n; j++) {
                double _Complex aij = a[i + (((long)j) * ((long)lda))];
                double beta_re = (__real__ aij) / ((__real__ alpha) + 1e-15);
                double beta_im = (__imag__ aij) / ((__real__ alpha) + 1e-15);
                (__real__ a[i + (((long)j) * ((long)lda))]) = beta_re;
                (__imag__ a[i + (((long)j) * ((long)lda))]) = beta_im;
            }
            
            // Apply Householder to remaining rows below row i
            if (i < m - 1) {
                for (int jj = i + 1; jj < m; jj++) {
                    double _Complex sum = a[jj + (((long)i) * ((long)lda))];
                    for (int j = i + 1; j < n; j++) {
                        double _Complex ajj_aij = a[jj + (((long)j) * ((long)lda))];
                        double _Complex ai_j = a[i + (((long)j) * ((long)lda))];
                        double _Complex conj_ai_j = (__real__ ai_j) - ((__imag__ ai_j));
                        
                        double prod_re = ((__real__ ajj_aij) * (__real__ conj_ai_j)) - ((__imag__ ajj_aij) * (- (__imag__ conj_ai_j)));
                        double prod_im = ((__real__ ajj_aij) * (- (__imag__ conj_ai_j))) + ((__imag__ ajj_aij) * (__real__ conj_ai_j));
                        
                        (__real__ sum) = (__real__ sum) + prod_re;
                        (__imag__ sum) = (__imag__ sum) + prod_im;
                    }
                    
                    double _Complex factor_re = ((__real__ tau[i]) * (__real__ sum)) - ((__imag__ tau[i]) * (__imag__ sum));
                    double _Complex factor_im = ((__real__ tau[i]) * (__imag__ sum)) + ((__imag__ tau[i]) * (__real__ sum));
                    
                    (__real__ a[jj + (((long)i) * ((long)lda))]) = (__real__ a[jj + (((long)i) * ((long)lda))]) - factor_re;
                    (__imag__ a[jj + (((long)i) * ((long)lda))]) = (__imag__ a[jj + (((long)i) * ((long)lda))]) - factor_im;
                    
                    for (int j = i + 1; j < n; j++) {
                        double _Complex ai_j = a[i + (((long)j) * ((long)lda))];
                        double prod_re = (factor_re * (__real__ ai_j)) - (factor_im * (__imag__ ai_j));
                        double prod_im = (factor_re * (__imag__ ai_j)) + (factor_im * (__real__ ai_j));
                        
                        (__real__ a[jj + (((long)j) * ((long)lda))]) = (__real__ a[jj + (((long)j) * ((long)lda))]) - prod_re;
                        (__imag__ a[jj + (((long)j) * ((long)lda))]) = (__imag__ a[jj + (((long)j) * ((long)lda))]) - prod_im;
                    }
                }
            }
        }
    }
    
    return 0;
}


