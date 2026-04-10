#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin,
                                   float *dmin1, float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee) {
    int active_count = *n0 - *i0 + 1;
    float min_value = 0.0F;

    (void)pp;
    (void)ieee;

    if (active_count <= 0) {
        *dmin = 0.0F;
        *dmin1 = 0.0F;
        *dmin2 = 0.0F;
        *dn = 0.0F;
        *dnm1 = 0.0F;
        *dnm2 = 0.0F;
        return;
    }

    for (int index = 0; index < active_count; ++index) {
        float value = z[index];

        if (value < 0.0F) {
            value = -value;
        }
        if (value > *tau) {
            value -= *tau;
        } else {
            value = 0.0F;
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
