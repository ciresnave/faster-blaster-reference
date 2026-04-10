#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlartg_(double *f, double *g, double *cs, double *sn, double *r) {
    if (*g == 0.0) {
        *cs = 1.0;
        *sn = 0.0;
        *r = *f;
    } else if (*f == 0.0) {
        *cs = 0.0;
        *sn = 1.0;
        *r = *g;
    } else {
        double f1 = *f;
        double g1 = *g;
        double scale = fabs(f1) > fabs(g1) ? fabs(f1) : fabs(g1);
        double fs = f1 / scale;
        double gs = g1 / scale;
        double r_val = scale * sqrt(fs * fs + gs * gs);
        *cs = f1 / r_val;
        *sn = g1 / r_val;
        if (fabs(*f) > fabs(*g) && *cs < 0.0) {
            *cs = -*cs;
            *sn = -*sn;
            r_val = -r_val;
        }
        *r = r_val;
    }
}

