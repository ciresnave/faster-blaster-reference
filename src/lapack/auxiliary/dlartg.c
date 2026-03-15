#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlartg_(double *f, double *g, double *cs, double *sn, double *r) {
    double safmin = 1e-308;
    double safmax = 1e+308;

    double f_abs = fabs(*f);
    double g_abs = fabs(*g);

    if (g_abs == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
        *r = *f;
    } else if (f_abs == 0.0) {
        *cs = 0.0;
        *sn = 1.0;
        *r = *g;
    } else {
        double scale = f_abs + g_abs;
        double fs = *f / scale;
        double gs = *g / scale;
        double r_val = scale * sqrt(fabs(fs) * fabs(fs) + fabs(gs) * fabs(gs));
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

/* dlartg: no-underscore C alias for Fortran-convention dlartg_ */
FBR_EXPORT void dlartg(double *f, double *g, double *cs, double *sn, double *r) {
    dlartg_(f, g, cs, sn, r);
}
