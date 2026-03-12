#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slasq5_(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1,
                        float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee) {
    // Update QR iteration
}

/* slasq5: no-underscore C alias for Fortran-convention slasq5_ */
FBR_EXPORT void slasq5(int *i0, int *n0, float *z, int *pp, float *tau, float *sigma, float *dmin, float *dmin1,
                        float *dmin2, float *dn, float *dnm1, float *dnm2, int *ieee) {
    slasq5_(i0, n0, z, pp, tau, sigma, dmin, dmin1, dmin2, dn, dnm1, dnm2, ieee);
}
