#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slartg_(float *f, float *g, float *cs, float *sn, float *r) {
    if (*g == 0.0f) {
        *cs = 1.0f;
        *sn = 0.0f;
        *r = *f;
    } else if (*f == 0.0f) {
        *cs = 0.0f;
        *sn = 1.0f;
        *r = *g;
    } else {
        float f1 = *f;
        float g1 = *g;
        float scale = fabsf(f1) > fabsf(g1) ? fabsf(f1) : fabsf(g1);
        float fs = f1 / scale;
        float gs = g1 / scale;
        float r_val = scale * sqrtf(fs * fs + gs * gs);
        *cs = f1 / r_val;
        *sn = g1 / r_val;
        if (fabsf(*f) > fabsf(*g) && *cs < 0.0f) {
            *cs = -*cs;
            *sn = -*sn;
            r_val = -r_val;
        }
        *r = r_val;
    }
}

