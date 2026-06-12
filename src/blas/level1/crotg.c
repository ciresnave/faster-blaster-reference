/**
#include "blas_complex.h"
 * @file crotg.c
 * @brief CROTG: compute complex Givens rotation
 */
#include <blas_reference.h>

static inline float fb_crotg_max(float left, float right) {
    return (left > right) ? left : right;
}

static inline float _Complex fb_crotg_make(float real_part, float imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static inline float cabsf_c(float_complex z) {
    return sqrtf((__real__(z) * __real__(z)) + (__imag__(z) * __imag__(z)));
}

/* CBLAS wrapper: modern pass-by-value convention */
FBR_EXPORT void cblas_crotg(float_complex *a, float_complex *b, float *c, float_complex *s) {
    const float_complex a_value = *a;
    const float_complex b_value = *b;
    const float a_abs = cabsf_c(a_value);
    const float b_abs = cabsf_c(b_value);

    if (b_abs == 0.0F) {
        *c = 1.0F;
        *s = 0.0F;
        return;
    }

    if (a_abs == 0.0F) {
        *c = 0.0F;
        *s = fb_crotg_make(crealf(b_value) / b_abs, -cimagf(b_value) / b_abs);
        *a = fb_crotg_make(b_abs, 0.0F);
        return;
    }

    const float scale = fb_crotg_max(a_abs, b_abs);
    const float a_ratio = a_abs / scale;
    const float b_ratio = b_abs / scale;
    const float norm = scale * sqrtf((a_ratio * a_ratio) + (b_ratio * b_ratio));
    const float a_real = crealf(a_value);
    const float a_imag = cimagf(a_value);
    const float b_real = crealf(b_value);
    const float b_imag = cimagf(b_value);
    const float phase_real = a_real / a_abs;
    const float phase_imag = a_imag / a_abs;
    const float s_real = ((phase_real * b_real) + (phase_imag * b_imag)) / norm;
    const float s_imag = ((-phase_real * b_imag) + (phase_imag * b_real)) / norm;

    *c = a_abs / norm;
    *s = fb_crotg_make(s_real, s_imag);
    *a = fb_crotg_make(phase_real * norm, phase_imag * norm);
}

FBR_EXPORT void crotg_(float _Complex *a, float _Complex *b, float *c, float _Complex *s) {
    cblas_crotg(a, b, c, s);
}
