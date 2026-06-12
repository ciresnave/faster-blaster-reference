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
static float fb_clartg_max(float left, float right) {
    return (left > right) ? left : right;
}

static float _Complex fb_clartg_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

LAPACK_AUX FBR_EXPORT void clartg_(const float _Complex *f, const float _Complex *g, float *cs, float _Complex *sn,
                                   float _Complex *r) {
    const float _Complex f_value = *f;
    const float _Complex g_value = *g;
    const float f_abs = cabsf(f_value);
    const float g_abs = cabsf(g_value);

    if (g_abs == 0.0f) {
        *cs = 1.0f;
        *sn = 0.0f;
        *r = f_value;
    } else if (f_abs == 0.0f) {
        const float g_real = crealf(g_value);
        const float g_imag = cimagf(g_value);

        *cs = 0.0f;
        *sn = fb_clartg_make(g_real / g_abs, -g_imag / g_abs);
        *r = g_abs;
    } else {
        const float scale = fb_clartg_max(f_abs, g_abs);
        const float f_ratio = f_abs / scale;
        const float g_ratio = g_abs / scale;
        const float norm = scale * sqrtf((f_ratio * f_ratio) + (g_ratio * g_ratio));
        const float f_real = crealf(f_value);
        const float f_imag = cimagf(f_value);
        const float g_real = crealf(g_value);
        const float g_imag = cimagf(g_value);
        const float phase_real = f_real / f_abs;
        const float phase_imag = f_imag / f_abs;
        const float sn_real = ((phase_real * g_real) + (phase_imag * g_imag)) / norm;
        const float sn_imag = ((-phase_real * g_imag) + (phase_imag * g_real)) / norm;

        *cs = f_abs / norm;
        *sn = fb_clartg_make(sn_real, sn_imag);
        *r = fb_clartg_make(phase_real * norm, phase_imag * norm);
    }
}
