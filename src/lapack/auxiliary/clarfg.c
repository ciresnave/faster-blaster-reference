/* clarfg - Generate Householder reflection (complex single precision) */
#include "../../../include/complex_math_builtins.h"

/**
 * CLARFG - Generate an elementary reflector (Householder reflection) - complex single precision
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
 */
void clarfg_ref(int n, float _Complex *alpha, float _Complex *x, int incx, float _Complex *tau) {
    if (n <= 1) {
        *tau = 0.0F;
        return;
    }

    /* Compute the norm of x: ||x||_2 */
    float xnorm = 0.0F;
    for (int i = 0; i < n - 1; i++) {
        float _Complex xi = x[(int)((long)i * (long)incx)];
        /* Manually extract real and imaginary parts */
        float re = (__real__ xi);
        float im = (__imag__ xi);
        xnorm += (re * re) + (im * im);
    }
    xnorm = sqrtf(xnorm);

    float _Complex alpha_val = *alpha;
    float _Complex beta;

    if (xnorm == 0.0F) {
        /* x is zero, so no reflection needed */
        *tau = 0.0F;
        return;
    }

    /* Compute |alpha| manually */
    float alpha_re = (__real__ alpha_val);
    float alpha_im = (__imag__ alpha_val);
    float alpha_abs = sqrtf((alpha_re * alpha_re) + (alpha_im * alpha_im));
    
    /* Determine beta with appropriate sign */
    if (alpha_abs == 0.0F) {
        beta = -xnorm;
    } else {
        /* beta = -(|alpha| + ||x||) * alpha / |alpha| */
        float _Complex sign_alpha = alpha_val / alpha_abs;
        beta = -(alpha_abs + xnorm) * sign_alpha;
    }

    /* Compute tau and sigma */
    float _Complex sigma = alpha_val - beta;
    
    float sigma_abs = sqrtf(((__real__ sigma) * (__real__ sigma)) + ((__imag__ sigma) * (__imag__ sigma)));
    if (sigma_abs > 0.0F) {
        /* Compute conjugate of beta: tau = sigma / conj(beta)
         * This is equivalent to: tau = sigma * beta / (|beta|^2) */
        float beta_re = (__real__ beta);
        float beta_im = (__imag__ beta);
        float beta_mag_sq = (beta_re * beta_re) + (beta_im * beta_im);
        
        if (beta_mag_sq > 0.0F) {
            float _Complex numerator = sigma * (__real__ beta - 1.0F * (__imag__ beta));
            *tau = numerator / beta_mag_sq;
        } else {
            *tau = 0.0F;
        }
        
        /* Normalize x: x := x / sigma */
        for (int i = 0; i < n - 1; i++) {
            x[(int)((long)i * (long)incx)] = x[(int)((long)i * (long)incx)] / sigma;
        }
    } else {
        *tau = 0.0F;
    }

    /* Set alpha to beta */
    *alpha = beta;
}


/* Fortran-compatible wrapper for CLARFG */
void clarfg_(int *n, float _Complex *alpha, float _Complex *x, int *incx, float _Complex *tau) {
    clarfg_ref(*n, alpha, x, *incx, tau);
}
