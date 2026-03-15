#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r) {
    double safmin = 1e-308;
    double safmax = 1e+308;

    double f_abs = cabs(*f);
    double g_abs = cabs(*g);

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
        double _Complex fs = *f / scale;
        double _Complex gs = *g / scale;
        double r_val = scale * sqrt(cabs(fs) * cabs(fs) + cabs(gs) * cabs(gs));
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

/* zlartg: no-underscore C alias for Fortran-convention zlartg_ */
FBR_EXPORT void zlartg(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn, double _Complex *r) {
    zlartg_(f, g, cs, sn, r);
}
