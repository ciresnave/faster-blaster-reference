#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static double fb_zlartg_max(double left, double right) {
    return (left > right) ? left : right;
}

static double _Complex fb_zlartg_make(double real_part, double imag_part) {
    return __builtin_complex(real_part, imag_part);
}

LAPACK_AUX FBR_EXPORT void zlartg_(const double _Complex *f, const double _Complex *g, double *cs, double _Complex *sn,
                                   double _Complex *r) {
    const double _Complex f_value = *f;
    const double _Complex g_value = *g;
    const double f_abs = cabs(f_value);
    const double g_abs = cabs(g_value);

    if (g_abs == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
        *r = f_value;
    } else if (f_abs == 0.0) {
        const double g_real = creal(g_value);
        const double g_imag = cimag(g_value);

        *cs = 0.0;
        *sn = fb_zlartg_make(g_real / g_abs, -g_imag / g_abs);
        *r = g_abs;
    } else {
        const double scale = fb_zlartg_max(f_abs, g_abs);
        const double f_ratio = f_abs / scale;
        const double g_ratio = g_abs / scale;
        const double norm = scale * sqrt((f_ratio * f_ratio) + (g_ratio * g_ratio));
        const double f_real = creal(f_value);
        const double f_imag = cimag(f_value);
        const double g_real = creal(g_value);
        const double g_imag = cimag(g_value);
        const double phase_real = f_real / f_abs;
        const double phase_imag = f_imag / f_abs;
        const double sn_real = ((phase_real * g_real) + (phase_imag * g_imag)) / norm;
        const double sn_imag = ((-phase_real * g_imag) + (phase_imag * g_real)) / norm;

        *cs = f_abs / norm;
        *sn = fb_zlartg_make(sn_real, sn_imag);
        *r = fb_zlartg_make(phase_real * norm, phase_imag * norm);
    }
}
