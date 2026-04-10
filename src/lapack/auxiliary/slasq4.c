#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slasq4_(int *i0, int *n0, float *z, int *pp, int *n0in, float *dmin, float *dmin1,
                                   float *dmin2, float *dn, float *dn1, float *dn2, float *tau, int *ttype, float *g) {
    int active_count = *n0 - *i0 + 1;
    float min_value;

    (void)n0in;

    *tau = 0.0F;
    *ttype = -1;
    *g = 0.0F;
    if (active_count <= 0) {
        return;
    }

    min_value = *dmin;
    if (*dmin1 < min_value) {
        min_value = *dmin1;
    }
    if (*dmin2 < min_value) {
        min_value = *dmin2;
    }
    if (*dn < min_value) {
        min_value = *dn;
    }
    if (*dn1 < min_value) {
        min_value = *dn1;
    }
    if (*dn2 < min_value) {
        min_value = *dn2;
    }
    if (min_value < 0.0F) {
        min_value = 0.0F;
    }

    *tau = min_value * 0.5F;
    *ttype = (*pp == 0) ? 1 : 2;
    *g = z[0];
    if (*g < 0.0F) {
        *g = -*g;
    }
}
