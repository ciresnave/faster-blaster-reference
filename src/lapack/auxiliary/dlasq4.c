#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlasq4_(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2,
                        double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g) {
    *tau = 0.0;
}

/* dlasq4: no-underscore C alias for Fortran-convention dlasq4_ */
FBR_EXPORT void dlasq4(int *i0, int *n0, double *z, int *pp, int *n0in, double *dmin, double *dmin1, double *dmin2,
                        double *dn, double *dn1, double *dn2, double *tau, int *ttype, double *g) {
    dlasq4_(i0, n0, z, pp, n0in, dmin, dmin1, dmin2, dn, dn1, dn2, tau, ttype, g);
}
