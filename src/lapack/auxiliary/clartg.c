/**
 * @file clartg.c
 * @brief CLARTG - Generate a complex plane (Givens) rotation
 *
 * Computes cs (real) and sn (complex) such that:
 *   [  cs  sn ] [ f ]   [ r ]
 *   [ -sn  cs ] [ g ] = [ 0 ]
 * with cs^2 + |sn|^2 = 1 and r = sqrt(|f|^2 + |g|^2)*sign(f).
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void clartg_(float _Complex *f, float _Complex *g, float *cs,
                        float _Complex *sn, float _Complex *r) {
    float f_abs = cabsf(*f);
    float g_abs = cabsf(*g);

    if (g_abs == 0.0f) {
        *cs = 1.0f;
        *sn = 0.0f;
        *r = *f;
    } else if (f_abs == 0.0f) {
        *cs = 0.0f;
        *sn = 1.0f;
        *r = *g;
    } else {
        float scale = f_abs + g_abs;
        float _Complex fs = *f / scale;
        float _Complex gs = *g / scale;
        float r_val = scale * sqrtf(cabsf(fs) * cabsf(fs) + cabsf(gs) * cabsf(gs));
        if (f_abs > g_abs) {
            *cs = f_abs / r_val;
            *sn = (*f / f_abs) * conjf(*g) / r_val;
        } else {
            *cs = g_abs / r_val;
            *sn = (*g / g_abs) * conjf(*f) / r_val;
        }
        *r = r_val * (*f / f_abs);
    }
}

