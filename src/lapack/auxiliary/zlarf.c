#include <stdlib.h>
#include "../../../include/complex_math_builtins.h"

/**
 * ZLARF - Apply an elementary reflector H to a general matrix C (complex double precision)
 *
 * Applies an elementary reflector H to a general m-by-n matrix C,
 * from either the left or the right. H is represented in the form:
 *   H = I - tau * v * v^H (for Hermitian reflector)
 */
void zlarf_ref(char side, char trans, int m, int n, const double _Complex *v, int incv,
               double _Complex tau, double _Complex *c, int ldc) {
    (void)trans;  /* Not used in this implementation */
    
    double tau_abs = sqrt(((__real__ tau) * (__real__ tau)) + ((__imag__ tau) * (__imag__ tau)));
    if (tau_abs < 1e-15) {
        return;  /* H = I, nothing to do */
    }

    if (side == 'L' || side == 'l') {
        double _Complex *w = (double _Complex *)malloc((size_t)n * sizeof(double _Complex));
        if (w == NULL) {
            return;
        }
        
        for (int j = 0; j < n; j++) {
            (__real__ w[j]) = 0.0;
            (__imag__ w[j]) = 0.0;
            for (int i = 0; i < m; i++) {
                long idx_v = (long)i * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                
                double v_re = (__real__ v[idx_v]);
                double v_im = -(__imag__ v[idx_v]);
                double c_re = (__real__ c[idx_c]);
                double c_im = (__imag__ c[idx_c]);
                
                double prod_re = (v_re * c_re) - (v_im * c_im);
                double prod_im = (v_re * c_im) + (v_im * c_re);
                
                (__real__ w[j]) += prod_re;
                (__imag__ w[j]) += prod_im;
            }
        }
        
        for (int i = 0; i < m; i++) {
            long idx_v = (long)i * (long)incv;
            double _Complex vi = v[idx_v];
            
            for (int j = 0; j < n; j++) {
                long idx_c = ((long)i * (long)ldc) + (long)j;
                
                double w_re = (__real__ w[j]);
                double w_im = -(__imag__ w[j]);
                
                double _Complex product;
                (__real__ product) = ((__real__ tau) * (__real__ vi)) - ((__imag__ tau) * (__imag__ vi));
                (__imag__ product) = ((__real__ tau) * (__imag__ vi)) + ((__imag__ tau) * (__real__ vi));
                
                double _Complex update;
                (__real__ update) = ((__real__ product) * w_re) - ((__imag__ product) * w_im);
                (__imag__ update) = ((__real__ product) * w_im) + ((__imag__ product) * w_re);
                
                (__real__ c[idx_c]) -= (__real__ update);
                (__imag__ c[idx_c]) -= (__imag__ update);
            }
        }
        
        free(w);
        
    } else if (side == 'R' || side == 'r') {
        double _Complex *w = (double _Complex *)malloc((size_t)m * sizeof(double _Complex));
        if (w == NULL) {
            return;
        }
        
        for (int i = 0; i < m; i++) {
            (__real__ w[i]) = 0.0;
            (__imag__ w[i]) = 0.0;
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                
                double c_re = (__real__ c[idx_c]);
                double c_im = (__imag__ c[idx_c]);
                double v_re = (__real__ v[idx_v]);
                double v_im = (__imag__ v[idx_v]);
                
                double prod_re = (c_re * v_re) - (c_im * v_im);
                double prod_im = (c_re * v_im) + (c_im * v_re);
                
                (__real__ w[i]) += prod_re;
                (__imag__ w[i]) += prod_im;
            }
        }
        
        for (int i = 0; i < m; i++) {
            double _Complex wi = tau * w[i];
            
            for (int j = 0; j < n; j++) {
                long idx_v = (long)j * (long)incv;
                long idx_c = ((long)i * (long)ldc) + (long)j;
                
                double v_re = (__real__ v[idx_v]);
                double v_im = -(__imag__ v[idx_v]);
                
                double _Complex update;
                (__real__ update) = ((__real__ wi) * v_re) - ((__imag__ wi) * v_im);
                (__imag__ update) = ((__real__ wi) * v_im) + ((__imag__ wi) * v_re);
                
                (__real__ c[idx_c]) -= (__real__ update);
                (__imag__ c[idx_c]) -= (__imag__ update);
            }
        }
        
        free(w);
    }
}


/* Fortran-compatible wrapper for ZLARF */
void zlarf_(char *side, char *trans, int *m, int *n,
            double _Complex *v, int *incv,
            double _Complex *tau, double _Complex *c, int *ldc) {
    zlarf_ref(*side, *trans, *m, *n, v, *incv, *tau, c, *ldc);
}
