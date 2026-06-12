#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slartg_(const float *f, const float *g, float *cs, float *sn, float *r) {
    const float f_value = *f;
    const float g_value = *g;

    if (g_value == 0.0f) {
        *cs = 1.0f;
        *sn = 0.0f;
        *r = f_value;
    } else if (f_value == 0.0f) {
        *cs = 0.0f;
        *sn = copysignf(1.0f, g_value);
        *r = fabsf(g_value);
    } else {
        const float scale = fmaxf(fabsf(f_value), fabsf(g_value));
        const float fs = f_value / scale;
        const float gs = g_value / scale;
        const float norm = scale * sqrtf((fs * fs) + (gs * gs));

        *r = copysignf(norm, f_value);
        *cs = f_value / *r;
        *sn = g_value / *r;
    }
}
