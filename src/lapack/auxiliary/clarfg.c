/* clarfg - Generate Householder reflection (complex single precision) */
#include "../../../include/complex_math_builtins.h"
#include <fbr_export.h>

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

    /* Compute ||x||_2 */
    float xnorm_sq = 0.0F;
    for (int i = 0; i < n - 1; i++) {
        float _Complex xi = x[(long)i * incx];
        float re = __real__(xi), im = __imag__(xi);
        xnorm_sq += re * re + im * im;
    }
    float xnorm = sqrtf(xnorm_sq);

    float alpha_re = __real__(*alpha);
    float alpha_im = __imag__(*alpha);

    /* If x == 0 and alpha is already real, no reflection needed */
    if (xnorm == 0.0F && alpha_im == 0.0F) {
        *tau = 0.0F;
        return;
    }

    /* Choose REAL beta, sign opposite to real(alpha) to avoid cancellation.
     * full_norm = ||[alpha; x]||_2
     */
    float full_norm = sqrtf(alpha_re * alpha_re + alpha_im * alpha_im + xnorm_sq);
    float beta_r = (alpha_re >= 0.0F) ? -full_norm : full_norm;

    /* sigma = alpha - beta  (complex: beta is real) */
    float _Complex sigma_c;
    __real__(sigma_c) = alpha_re - beta_r;
    __imag__(sigma_c) = alpha_im;

    /* tau = -sigma_c / beta_r  (equivalently, (beta - alpha) / beta) */
    __real__(*tau) = -__real__(sigma_c) / beta_r;
    __imag__(*tau) = -__imag__(sigma_c) / beta_r;

    /* Normalize x: x[i] /= sigma */
    for (int i = 0; i < n - 1; i++) {
        x[(long)i * incx] = x[(long)i * incx] / sigma_c;
    }

    /* alpha := beta (real) */
    __real__(*alpha) = beta_r;
    __imag__(*alpha) = 0.0F;
}


/* Fortran-compatible wrapper for CLARFG */
FBR_EXPORT void clarfg_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx, float _Complex *tau) {
    clarfg_ref(*n, alpha, x, *incx, tau);
}
