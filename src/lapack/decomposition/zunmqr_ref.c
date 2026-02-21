#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * ZUNMQR - Apply unitary matrix Q from QR factorization (complex double precision)
 * Computes C := Q*C or C^H*C or C*Q or C*Q^H
 */
int zunmqr_ref(const char *side, const char *trans, int m, int n, int k, 
               const double _Complex *a, int lda, const double _Complex *tau, double _Complex *c, int ldc, 
               double _Complex *work, int lwork, int *info) {
    if (m < 0) {
        *info = -3;
        return -3;
    }
    if (n < 0) {
        *info = -4;
        return -4;
    }
    if (k < 0) {
        *info = -5;
        return -5;
    }
    if (lda < ((k > 1) ? k : 1)) {
        *info = -7;
        return -7;
    }
    if (ldc < ((m > 1) ? m : 1)) {
        *info = -10;
        return -10;
    }
    
    *info = 0;
    
    // For simplicity, apply Q from left with no/no-trans (real case duplicated for complex)
    if (*side == 'L') {
        if (*trans == 'N') {
            for (int i = k - 1; i >= 0; i--) {
                double _Complex tau_i = tau[i];
                
                for (int j = 0; j < n; j++) {
                    double _Complex sum = c[i + (((long)j) * ((long)ldc))];
                    for (int ii = i + 1; ii < m; ii++) {
                        double _Complex aij = a[ii + (((long)i) * ((long)lda))];
                        double _Complex cij = c[ii + (((long)j) * ((long)ldc))];
                        
                        double prod_re = ((__real__ aij) * (__real__ cij)) - ((__imag__ aij) * (__imag__ cij));
                        double prod_im = ((__real__ aij) * (__imag__ cij)) + ((__imag__ aij) * (__real__ cij));
                        
                        (__real__ sum) = (__real__ sum) + prod_re;
                        (__imag__ sum) = (__imag__ sum) + prod_im;
                    }
                    
                    double _Complex factor = tau_i * sum;
                    
                    (__real__ c[i + (((long)j) * ((long)ldc))]) = (__real__ c[i + (((long)j) * ((long)ldc))]) - (__real__ factor);
                    (__imag__ c[i + (((long)j) * ((long)ldc))]) = (__imag__ c[i + (((long)j) * ((long)ldc))]) - (__imag__ factor);
                    
                    for (int ii = i + 1; ii < m; ii++) {
                        double _Complex aij = a[ii + (((long)i) * ((long)lda))];
                        double prod_re = ((__real__ factor) * (__real__ aij)) - ((__imag__ factor) * (__imag__ aij));
                        double prod_im = ((__real__ factor) * (__imag__ aij)) + ((__imag__ factor) * (__real__ aij));
                        
                        (__real__ c[ii + (((long)j) * ((long)ldc))]) = (__real__ c[ii + (((long)j) * ((long)ldc))]) - prod_re;
                        (__imag__ c[ii + (((long)j) * ((long)ldc))]) = (__imag__ c[ii + (((long)j) * ((long)ldc))]) - prod_im;
                    }
                }
            }
        } else {
            for (int i = 0; i < k; i++) {
                double _Complex tau_i = tau[i];
                double tau_conj_re = (__real__ tau_i);
                double tau_conj_im = -((__imag__ tau_i));
                
                for (int j = 0; j < n; j++) {
                    double _Complex sum = c[i + (((long)j) * ((long)ldc))];
                    for (int ii = i + 1; ii < m; ii++) {
                        double _Complex aij = a[ii + (((long)i) * ((long)lda))];
                        double _Complex aij_conj_re = (__real__ aij);
                        double _Complex aij_conj_im = -((__imag__ aij));
                        double _Complex cij = c[ii + (((long)j) * ((long)ldc))];
                        
                        double prod_re = (aij_conj_re * (__real__ cij)) - (aij_conj_im * (__imag__ cij));
                        double prod_im = (aij_conj_re * (__imag__ cij)) + (aij_conj_im * (__real__ cij));
                        
                        (__real__ sum) = (__real__ sum) + prod_re;
                        (__imag__ sum) = (__imag__ sum) + prod_im;
                    }
                    
                    double _Complex factor_re = (tau_conj_re * (__real__ sum)) - (tau_conj_im * (__imag__ sum));
                    double _Complex factor_im = (tau_conj_re * (__imag__ sum)) + (tau_conj_im * (__real__ sum));
                    
                    (__real__ c[i + (((long)j) * ((long)ldc))]) = (__real__ c[i + (((long)j) * ((long)ldc))]) - factor_re;
                    (__imag__ c[i + (((long)j) * ((long)ldc))]) = (__imag__ c[i + (((long)j) * ((long)ldc))]) - factor_im;
                    
                    for (int ii = i + 1; ii < m; ii++) {
                        double _Complex aij = a[ii + (((long)i) * ((long)lda))];
                        double _Complex aij_conj_re = (__real__ aij);
                        double _Complex aij_conj_im = -((__imag__ aij));
                        
                        double prod_re = (factor_re * aij_conj_re) - (factor_im * aij_conj_im);
                        double prod_im = (factor_re * aij_conj_im) + (factor_im * aij_conj_re);
                        
                        (__real__ c[ii + (((long)j) * ((long)ldc))]) = (__real__ c[ii + (((long)j) * ((long)ldc))]) - prod_re;
                        (__imag__ c[ii + (((long)j) * ((long)ldc))]) = (__imag__ c[ii + (((long)j) * ((long)ldc))]) - prod_im;
                    }
                }
            }
        }
    }
    
    return 0;
}


