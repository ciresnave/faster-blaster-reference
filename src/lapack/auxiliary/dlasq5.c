#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlasq5_(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1,
                        double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee) {
    // Update QR iteration
}

/* dlasq5: no-underscore C alias for Fortran-convention dlasq5_ */
FBR_EXPORT void dlasq5(int *i0, int *n0, double *z, int *pp, double *tau, double *sigma, double *dmin, double *dmin1,
                        double *dmin2, double *dn, double *dnm1, double *dnm2, int *ieee) {
    dlasq5_(i0, n0, z, pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee);
}
