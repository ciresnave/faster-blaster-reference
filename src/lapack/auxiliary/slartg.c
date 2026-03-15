#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slartg_(float *f, float *g, float *cs, float *sn, float *r) {
    float safmin = 1e-38f;
    float safmax = 1e+38f;

    float f_abs = fabsf(*f);
    float g_abs = fabsf(*g);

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
        float fs = *f / scale;
        float gs = *g / scale;
        float r_val = scale * sqrtf(fabsf(fs) * fabsf(fs) + fabsf(gs) * fabsf(gs));
        if (f_abs > g_abs) {
            *cs = f_abs / r_val;
            *sn = (*f / f_abs) * (*g) / r_val;
        } else {
            *cs = g_abs / r_val;
            *sn = (*g / g_abs) * (*f) / r_val;
        }
        *r = r_val;
    }
}

/* slartg: no-underscore C alias for Fortran-convention slartg_ */
FBR_EXPORT void slartg(float *f, float *g, float *cs, float *sn, float *r) {
    slartg_(f, g, cs, sn, r);
}
