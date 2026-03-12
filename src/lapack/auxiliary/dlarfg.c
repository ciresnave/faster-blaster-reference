#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/**
 * DLARFG - Generate an elementary reflector (Householder reflection) - double precision
 *
 * Generates an elementary reflector H of order n such that:
 *   H * [ alpha ]  = [ beta ]
 *       [ x     ]    [ 0    ]
 *
 * where H = I - tau*v*v^H / 2 with v = [ 1; x ]
 * 
 * The reflector H is characterized by tau and the vector v.
 * Usually v is stored implicitly as the input x with a leading 1.
 *
 * Parameters:
 *   n:      The order of the reflector (length of x + 1)
 *   alpha:  [in/out] The scalar alpha. On output, contains beta
 *   x:      [in/out] Array of length n-1. On output contains v[2:n]
 *   incx:   The increment between elements of x
 *   tau:    [out] The scalar tau used in H = I - tau*v*v^T/2
 *
 * Returns: None
 */
FBR_EXPORT void dlarfg_ref(int n, double *alpha, double *x, int incx, double *tau) {
    if (n <= 1) {
        *tau = 0.0;
        return;
    }

    /* Compute the norm of x */
    double xnorm = 0.0;
    for (int i = 0; i < n - 1; i++) {
        double xi = x[(int)((long)i * (long)incx)];
        xnorm += xi * xi;
    }
    xnorm = sqrt(xnorm);

    double alpha_val = *alpha;
    double beta;

    if (xnorm == 0.0) {
        /* x is zero, so no reflection needed */
        *tau = 0.0;
        return;
    }

    /* Determine the sign of beta to avoid cancellation.
     * We want beta to have opposite sign from alpha to maximize
     * the distance moved and avoid numerical cancellation.
     */
    if (alpha_val >= 0.0) {
        beta = -sqrt((alpha_val * alpha_val) + (xnorm * xnorm));
    } else {
        beta = sqrt((alpha_val * alpha_val) + (xnorm * xnorm));
    }

    /* Compute tau = (beta - alpha) / beta  [LAPACK sign convention] */
    double sigma = alpha_val - beta;

    /* Scale x by 1/sigma for numerical stability */
    if (sigma != 0.0) {
        *tau = -sigma / beta;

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


