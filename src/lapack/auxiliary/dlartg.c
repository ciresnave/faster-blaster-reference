#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlartg_(const double *f, const double *g, double *cs, double *sn, double *r) {
    const double f_value = *f;
    const double g_value = *g;

    if (g_value == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
        *r = f_value;
    } else if (f_value == 0.0) {
        *cs = 0.0;
        *sn = copysign(1.0, g_value);
        *r = fabs(g_value);
    } else {
        const double scale = fmax(fabs(f_value), fabs(g_value));
        const double fs = f_value / scale;
        const double gs = g_value / scale;
        const double norm = scale * sqrt((fs * fs) + (gs * gs));

        *r = copysign(norm, f_value);
        *cs = f_value / *r;
        *sn = g_value / *r;
    }
}
