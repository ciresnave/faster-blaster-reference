#include "../include/complex_math_builtins.h"
#include "../../../include/complex_math_builtins.h"

/**
 * ZLARFG - Generate an elementary reflector (Householder reflection) - double precision complex
 *
 * Generates an elementary reflector H of order n such that:
 *   H * [ alpha ]  = [ beta ]
 *       [ x     ]    [ 0    ]
 *
 * where H = I - tau*v*v^H / 2 with v = [ 1; x ]
 * 
 * The reflector H is characterized by tau (complex) and the vector v.
 * Usually v is stored implicitly as the input x with a leading 1.
 *
 * Parameters:
 *   n:      The order of the reflector (length of x + 1)
 *   alpha:  [in/out] Complex scalar alpha. On output, contains beta
 *   x:      [in/out] Array of complex values, length n-1. On output contains v[2:n]
 *   incx:   The increment between elements of x
 *   tau:    [out] Complex scalar tau used in H = I - tau*v*v^H/2
 *
 * Returns: None
 */
void zlarfg_ref(int n, double _Complex *alpha, double _Complex *x, int incx, double _Complex *tau) {
    if (n <= 1) {
        *tau = 0.0;
        return;
    }

    /* Compute the norm of x: ||x||_2 */
    double xnorm = 0.0;
    for (int i = 0; i < n - 1; i++) {
        double _Complex xi = x[(int)((long)i * (long)incx)];
        /* Manually extract real and imaginary parts */
        double re = (__real__ xi);
        double im = (__imag__ xi);
        xnorm += (re * re) + (im * im);
    }
    xnorm = sqrt(xnorm);

    double _Complex alpha_val = *alpha;
    double _Complex beta;

    if (xnorm == 0.0) {
        /* x is zero, so no reflection needed */
        *tau = 0.0;
        return;
    }

    /* Compute |alpha| manually */
    double alpha_re = (__real__ alpha_val);
    double alpha_im = (__imag__ alpha_val);
    double alpha_abs = sqrt((alpha_re * alpha_re) + (alpha_im * alpha_im));
    
    /* Determine beta with appropriate sign */
    if (alpha_abs == 0.0) {
        beta = -xnorm;
    } else {
        /* beta = -(|alpha| + ||x||) * alpha / |alpha| */
        double _Complex sign_alpha = alpha_val / alpha_abs;
        beta = -(alpha_abs + xnorm) * sign_alpha;
    }

    /* Compute tau and sigma */
    double _Complex sigma = alpha_val - beta;
    
    double sigma_abs = sqrt(((__real__ sigma) * (__real__ sigma)) + ((__imag__ sigma) * (__imag__ sigma)));
    if (sigma_abs > 0.0) {
        /* Compute conjugate of beta: tau = sigma / conj(beta)
         * This is equivalent to: tau = sigma * beta / (|beta|^2) */
        double beta_re = (__real__ beta);
        double beta_im = (__imag__ beta);
        double beta_mag_sq = (beta_re * beta_re) + (beta_im * beta_im);
        
        if (beta_mag_sq > 0.0) {
            /* Create complex: beta_re - i*beta_im */
            double _Complex beta_conj = alpha_val;
            (__real__ beta_conj) = beta_re;
            (__imag__ beta_conj) = -beta_im;
            
            *tau = sigma / beta_conj;
        } else {
            *tau = 0.0;
        }
        
        /* Normalize x: x := x / sigma */
        for (int i = 0; i < n - 1; i++) {
            x[(int)((long)i * (long)incx)] = x[(int)((long)i * (long)incx)] / sigma;
        }
    } else {
        *tau = 0.0;
    }

    /* Set alpha to beta */
    *alpha = beta;
}



/* Fortran-compatible wrapper for ZLARFG */
void zlarfg_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau) {
    zlarfg_ref(*n, alpha, x, *incx, tau);
}
