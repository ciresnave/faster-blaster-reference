#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1,
                                   double *dmin2, double *dn, double *dn1, double *dn2, double *tau, int *ttype,
                                   double *g) {
    int active_count = *n0 - *i0 + 1;
    double min_value;

    (void)n0in;

    *tau = 0.0;
    *ttype = -1;
    *g = 0.0;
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
    if (min_value < 0.0) {
        min_value = 0.0;
    }

    *tau = min_value * 0.5;
    *ttype = (*pp == 0) ? 1 : 2;
    *g = z[0];
    if (*g < 0.0) {
        *g = -*g;
    }
}
