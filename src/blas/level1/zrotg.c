/**
#include "blas_complex.h"
 * @file zrotg.c
 * @brief ZROTG: compute complex Givens rotation
 */
#include <blas_reference.h>

static double fb_zrotg_max(double left, double right) {
    return (left > right) ? left : right;
}

static double _Complex fb_zrotg_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

static inline double cabs_z(double_complex z) {
    return sqrt((__real__(z) * __real__(z)) + (__imag__(z) * __imag__(z)));
}

/* CBLAS wrapper: modern pass-by-value convention */
FBR_EXPORT void cblas_zrotg(double_complex *a, double_complex *b, double *c, double_complex *s) {
    const double_complex a_value = *a;
    const double_complex b_value = *b;
    const double a_abs = cabs_z(a_value);
    const double b_abs = cabs_z(b_value);

    if (b_abs == 0.0) {
        *c = 1.0;
        *s = 0.0;
        return;
    }

    if (a_abs == 0.0) {
        *c = 0.0;
        *s = fb_zrotg_make(creal(b_value) / b_abs, -cimag(b_value) / b_abs);
        *a = fb_zrotg_make(b_abs, 0.0);
        return;
    }

    const double scale = fb_zrotg_max(a_abs, b_abs);
    const double a_ratio = a_abs / scale;
    const double b_ratio = b_abs / scale;
    const double norm = scale * sqrt((a_ratio * a_ratio) + (b_ratio * b_ratio));
    const double a_real = creal(a_value);
    const double a_imag = cimag(a_value);
    const double b_real = creal(b_value);
    const double b_imag = cimag(b_value);
    const double phase_real = a_real / a_abs;
    const double phase_imag = a_imag / a_abs;
    const double s_real = ((phase_real * b_real) + (phase_imag * b_imag)) / norm;
    const double s_imag = ((-phase_real * b_imag) + (phase_imag * b_real)) / norm;

    *c = a_abs / norm;
    *s = fb_zrotg_make(s_real, s_imag);
    *a = fb_zrotg_make(phase_real * norm, phase_imag * norm);
}

FBR_EXPORT void zrotg_(double _Complex *a, double _Complex *b, double *c, double _Complex *s) {
    cblas_zrotg(a, b, c, s);
}
