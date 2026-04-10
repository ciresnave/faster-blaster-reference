#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin,
                                   double *dmin1, double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee) {
    int active_count = *n0 - *i0 + 1;
    double min_value = 0.0;

    (void)pp;
    (void)ieee;

    if (active_count <= 0) {
        *dmin = 0.0;
        *dmin1 = 0.0;
        *dmin2 = 0.0;
        *dn = 0.0;
        *dnm1 = 0.0;
        *dnm2 = 0.0;
        return;
    }

    for (int index = 0; index < active_count; ++index) {
        double value = z[index];

        if (value < 0.0) {
            value = -value;
        }
        if (value > *tau) {
            value -= *tau;
        } else {
            value = 0.0;
        }
        z[index] = value;
        if (index == 0 || value < min_value) {
            min_value = value;
        }
    }

    *sigma += *tau;
    *dmin = min_value;
    *dn = z[active_count - 1];
    *dnm1 = (active_count > 1) ? z[active_count - 2] : *dn;
    *dnm2 = (active_count > 2) ? z[active_count - 3] : *dnm1;
    *dmin1 = *dnm1;
    *dmin2 = *dnm2;
}
