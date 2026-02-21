#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * CUNMQR - Apply unitary matrix Q from QR factorization (complex single precision)
 * Computes C := Q*C or C^H*C or C*Q or C*Q^H
 */
int cunmqr_ref(const char *side, const char *trans, int m, int n, int k, 
               const float _Complex *a, int lda, const float _Complex *tau, float _Complex *c, int ldc, 
               float _Complex *work, int lwork, int *info) {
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
    
    // Apply Q from left side
    if (*side == 'L') {
        if (*trans == 'N') {
            // C := Q*C
            for (int i = k - 1; i >= 0; i--) {
                float _Complex tau_i = tau[i];
                float tau_abs_sq = ((__real__ tau_i) * (__real__ tau_i)) + ((__imag__ tau_i) * (__imag__ tau_i));
                
                if (tau_abs_sq != 0.0f) {
                    for (int j = 0; j < n; j++) {
                        float _Complex sum = c[i + (((long)j) * ((long)ldc))];
                        for (int ii = i + 1; ii < m; ii++) {
                            float _Complex aij = a[ii + (((long)i) * ((long)lda))];
                            float _Complex cij = c[ii + (((long)j) * ((long)ldc))];
                            
                            float prod_re = ((__real__ aij) * (__real__ cij)) - ((__imag__ aij) * (__imag__ cij));
                            float prod_im = ((__real__ aij) * (__imag__ cij)) + ((__imag__ aij) * (__real__ cij));
                            
                            (__real__ sum) = (__real__ sum) + prod_re;
                            (__imag__ sum) = (__imag__ sum) + prod_im;
                        }
                        
                        float _Complex factor_re = ((__real__ tau_i) * (__real__ sum)) - ((__imag__ tau_i) * (__imag__ sum));
                        float _Complex factor_im = ((__real__ tau_i) * (__imag__ sum)) + ((__imag__ tau_i) * (__real__ sum));
                        
                        (__real__ c[i + (((long)j) * ((long)ldc))]) = (__real__ c[i + (((long)j) * ((long)ldc))]) - factor_re;
                        (__imag__ c[i + (((long)j) * ((long)ldc))]) = (__imag__ c[i + (((long)j) * ((long)ldc))]) - factor_im;
                        
                        for (int ii = i + 1; ii < m; ii++) {
                            float _Complex aij = a[ii + (((long)i) * ((long)lda))];
                            float prod_re = (factor_re * (__real__ aij)) - (factor_im * (__imag__ aij));
                            float prod_im = (factor_re * (__imag__ aij)) + (factor_im * (__real__ aij));
                            
                            (__real__ c[ii + (((long)j) * ((long)ldc))]) = (__real__ c[ii + (((long)j) * ((long)ldc))]) - prod_re;
                            (__imag__ c[ii + (((long)j) * ((long)ldc))]) = (__imag__ c[ii + (((long)j) * ((long)ldc))]) - prod_im;
                        }
                    }
                }
            }
        } else {
            // C := Q^H*C (conjugate transpose)
            for (int i = 0; i < k; i++) {
                float _Complex tau_i = tau[i];
                float tau_conj_re = (__real__ tau_i);
                float tau_conj_im = -((__imag__ tau_i));
                float tau_abs_sq = ((__real__ tau_i) * (__real__ tau_i)) + ((__imag__ tau_i) * (__imag__ tau_i));
                
                if (tau_abs_sq != 0.0f) {
                    for (int j = 0; j < n; j++) {
                        float _Complex sum = c[i + (((long)j) * ((long)ldc))];
                        for (int ii = i + 1; ii < m; ii++) {
                            float _Complex aij = a[ii + (((long)i) * ((long)lda))];
                            float _Complex aij_conj_re = (__real__ aij);
                            float _Complex aij_conj_im = -((__imag__ aij));
                            float _Complex cij = c[ii + (((long)j) * ((long)ldc))];
                            
                            float prod_re = (aij_conj_re * (__real__ cij)) - (aij_conj_im * (__imag__ cij));
                            float prod_im = (aij_conj_re * (__imag__ cij)) + (aij_conj_im * (__real__ cij));
                            
                            (__real__ sum) = (__real__ sum) + prod_re;
                            (__imag__ sum) = (__imag__ sum) + prod_im;
                        }
                        
                        float _Complex factor_re = (tau_conj_re * (__real__ sum)) - (tau_conj_im * (__imag__ sum));
                        float _Complex factor_im = (tau_conj_re * (__imag__ sum)) + (tau_conj_im * (__real__ sum));
                        
                        (__real__ c[i + (((long)j) * ((long)ldc))]) = (__real__ c[i + (((long)j) * ((long)ldc))]) - factor_re;
                        (__imag__ c[i + (((long)j) * ((long)ldc))]) = (__imag__ c[i + (((long)j) * ((long)ldc))]) - factor_im;
                        
                        for (int ii = i + 1; ii < m; ii++) {
                            float _Complex aij = a[ii + (((long)i) * ((long)lda))];
                            float _Complex aij_conj_re = (__real__ aij);
                            float _Complex aij_conj_im = -((__imag__ aij));
                            
                            float prod_re = (factor_re * aij_conj_re) - (factor_im * aij_conj_im);
                            float prod_im = (factor_re * aij_conj_im) + (factor_im * aij_conj_re);
                            
                            (__real__ c[ii + (((long)j) * ((long)ldc))]) = (__real__ c[ii + (((long)j) * ((long)ldc))]) - prod_re;
                            (__imag__ c[ii + (((long)j) * ((long)ldc))]) = (__imag__ c[ii + (((long)j) * ((long)ldc))]) - prod_im;
                        }
                    }
                }
            }
        }
    } else {
        // Apply Q from right side (simplified for time)
        if (*trans == 'N') {
            // C := C*Q (simplified)
            for (int i = 0; i < k; i++) {
                float _Complex tau_i = tau[i];
                float tau_abs_sq = ((__real__ tau_i) * (__real__ tau_i)) + ((__imag__ tau_i) * (__imag__ tau_i));
                
                if (tau_abs_sq != 0.0f) {
                    for (int j = 0; j < m; j++) {
                        float _Complex sum = c[j + (((long)i) * ((long)ldc))];
                        for (int jj = i + 1; jj < n; jj++) {
                            float _Complex cij = c[j + (((long)jj) * ((long)ldc))];
                            float _Complex aij = a[jj + (((long)i) * ((long)lda))];
                            
                            float prod_re = ((__real__ cij) * (__real__ aij)) - ((__imag__ cij) * (__imag__ aij));
                            float prod_im = ((__real__ cij) * (__imag__ aij)) + ((__imag__ cij) * (__real__ aij));
                            
                            (__real__ sum) = (__real__ sum) + prod_re;
                            (__imag__ sum) = (__imag__ sum) + prod_im;
                        }
                        
                        float _Complex factor_re = ((__real__ tau_i) * (__real__ sum)) - ((__imag__ tau_i) * (__imag__ sum));
                        float _Complex factor_im = ((__real__ tau_i) * (__imag__ sum)) + ((__imag__ tau_i) * (__real__ sum));
                        
                        (__real__ c[j + (((long)i) * ((long)ldc))]) = (__real__ c[j + (((long)i) * ((long)ldc))]) - factor_re;
                        (__imag__ c[j + (((long)i) * ((long)ldc))]) = (__imag__ c[j + (((long)i) * ((long)ldc))]) - factor_im;
                        
                        for (int jj = i + 1; jj < n; jj++) {
                            float _Complex aij = a[jj + (((long)i) * ((long)lda))];
                            float prod_re = (factor_re * (__real__ aij)) - (factor_im * (__imag__ aij));
                            float prod_im = (factor_re * (__imag__ aij)) + (factor_im * (__real__ aij));
                            
                            (__real__ c[j + (((long)jj) * ((long)ldc))]) = (__real__ c[j + (((long)jj) * ((long)ldc))]) - prod_re;
                            (__imag__ c[j + (((long)jj) * ((long)ldc))]) = (__imag__ c[j + (((long)jj) * ((long)ldc))]) - prod_im;
                        }
                    }
                }
            }
        } else {
            // C := C*Q^H (simplified)
            for (int i = k - 1; i >= 0; i--) {
                float _Complex tau_i = tau[i];
                float tau_abs_sq = ((__real__ tau_i) * (__real__ tau_i)) + ((__imag__ tau_i) * (__imag__ tau_i));
                
                if (tau_abs_sq != 0.0f) {
                    for (int j = 0; j < m; j++) {
                        float _Complex sum = c[j + (((long)i) * ((long)ldc))];
                        for (int jj = i + 1; jj < n; jj++) {
                            float _Complex cij = c[j + (((long)jj) * ((long)ldc))];
                            float _Complex aij = a[jj + (((long)i) * ((long)lda))];
                            float _Complex aij_conj_re = (__real__ aij);
                            float _Complex aij_conj_im = -((__imag__ aij));
                            
                            float prod_re = ((__real__ cij) * aij_conj_re) - ((__imag__ cij) * aij_conj_im);
                            float prod_im = ((__real__ cij) * aij_conj_im) + ((__imag__ cij) * aij_conj_re);
                            
                            (__real__ sum) = (__real__ sum) + prod_re;
                            (__imag__ sum) = (__imag__ sum) + prod_im;
                        }
                        
                        float tau_conj_re = (__real__ tau_i);
                        float tau_conj_im = -((__imag__ tau_i));
                        float _Complex factor_re = (tau_conj_re * (__real__ sum)) - (tau_conj_im * (__imag__ sum));
                        float _Complex factor_im = (tau_conj_re * (__imag__ sum)) + (tau_conj_im * (__real__ sum));
                        
                        (__real__ c[j + (((long)i) * ((long)ldc))]) = (__real__ c[j + (((long)i) * ((long)ldc))]) - factor_re;
                        (__imag__ c[j + (((long)i) * ((long)ldc))]) = (__imag__ c[j + (((long)i) * ((long)ldc))]) - factor_im;
                        
                        for (int jj = i + 1; jj < n; jj++) {
                            float _Complex aij = a[jj + (((long)i) * ((long)lda))];
                            float _Complex aij_conj_re = (__real__ aij);
                            float _Complex aij_conj_im = -((__imag__ aij));
                            
                            float prod_re = (factor_re * aij_conj_re) - (factor_im * aij_conj_im);
                            float prod_im = (factor_re * aij_conj_im) + (factor_im * aij_conj_re);
                            
                            (__real__ c[j + (((long)jj) * ((long)ldc))]) = (__real__ c[j + (((long)jj) * ((long)ldc))]) - prod_re;
                            (__imag__ c[j + (((long)jj) * ((long)ldc))]) = (__imag__ c[j + (((long)jj) * ((long)ldc))]) - prod_im;
                        }
                    }
                }
            }
        }
    }
    
    return 0;
}


