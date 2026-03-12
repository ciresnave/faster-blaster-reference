#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
#include <stdlib.h>

/**
 * SLARFG - Generate an elementary reflector (Householder reflection)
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
FBR_EXPORT void slarfg_ref(int n, float *alpha, float *x, int incx, float *tau) {
    if (n <= 1) {
        *tau = 0.0F;
        return;
    }

    /* Compute the norm of x */
    float xnorm = 0.0F;
    for (int i = 0; i < n - 1; i++) {
        float xi = x[i * incx];
        xnorm += xi * xi;
    }
    xnorm = sqrtf(xnorm);

    float alpha_val = *alpha;
    float beta;

    if (xnorm == 0.0F) {
        /* x is zero, so no reflection needed */
        *tau = 0.0F;
        return;
    }

    /* Determine the sign of beta to avoid cancellation.
     * We want beta to have opposite sign from alpha to maximize
     * the distance moved and avoid numerical cancellation.
     */
    if (alpha_val >= 0.0F) {
        beta = -sqrtf((alpha_val * alpha_val) + (xnorm * xnorm));
    } else {
        beta = sqrtf((alpha_val * alpha_val) + (xnorm * xnorm));
    }

    /* Compute tau = (beta - alpha) / beta  [LAPACK sign convention] */
    float sigma = alpha_val - beta;

    /* Scale x by 1/sigma for numerical stability */
    if (sigma != 0.0F) {
        *tau = -sigma / beta;

        /* Normalize x: x := x / sigma */
        for (int i = 0; i < n - 1; i++) {
            x[i * incx] = x[i * incx] / sigma;
        }
    } else {
        *tau = 0.0F;
    }

    /* Set alpha to beta */
    *alpha = beta;
}


