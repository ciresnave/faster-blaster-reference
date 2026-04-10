#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlartg_(double _Complex *f, double _Complex *g, double *cs, double _Complex *sn,
                                   double _Complex *r) {
    double f_abs = cabs(*f);
    double g_abs = cabs(*g);

    if (g_abs == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
        *r = *f;
    } else if (f_abs == 0.0) {
        *cs = 0.0;
        *sn = conj(*g) / g_abs;
        *r = g_abs;
    } else {
        double scale = f_abs + g_abs;
        double _Complex fs = *f / scale;
        double _Complex gs = *g / scale;
        double r_val = scale * sqrt(cabs(fs) * cabs(fs) + cabs(gs) * cabs(gs));
        *cs = f_abs / r_val;
        *sn = (*f / f_abs) * conj(*g) / r_val;
        *r = (*f / f_abs) * r_val;
    }
}

