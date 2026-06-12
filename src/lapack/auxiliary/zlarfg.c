#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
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

    /* Compute ||x||_2 */
    double xnorm_sq = 0.0;
    for (int i = 0; i < n - 1; i++) {
        double _Complex xi = x[(long)i * incx];
        double re = __real__(xi), im = __imag__(xi);
        xnorm_sq += re * re + im * im;
    }

    double alpha_re = __real__(*alpha);
    double alpha_im = __imag__(*alpha);
    double xnorm = sqrt(xnorm_sq);

    /* If x == 0 and alpha is already real, no reflection needed */
    if (xnorm == 0.0 && alpha_im == 0.0) {
        *tau = 0.0;
        return;
    }

    /* Choose REAL beta, sign opposite to real(alpha) to avoid cancellation. */
    double full_norm = sqrt(alpha_re * alpha_re + alpha_im * alpha_im + xnorm_sq);
    double beta_r = (alpha_re >= 0.0) ? -full_norm : full_norm;

    /* sigma = alpha - beta  (complex: beta is real) */
    double _Complex sigma_c = __builtin_complex(alpha_re - beta_r, alpha_im);

    /* tau = -sigma_c / beta_r  (equivalently, (beta - alpha) / beta) */
    *tau = __builtin_complex(-__real__(sigma_c) / beta_r, -__imag__(sigma_c) / beta_r);

    /* Normalize x: x[i] /= sigma */
    for (int i = 0; i < n - 1; i++) {
        x[(long)i * incx] = x[(long)i * incx] / sigma_c;
    }

    /* alpha := beta (real) */
    *alpha = __builtin_complex(beta_r, 0.0);
}


/* Fortran-compatible wrapper for ZLARFG */
FBR_EXPORT void zlarfg_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx,
                        double _Complex *tau) {
    zlarfg_ref(*n, alpha, x, *incx, tau);
}
