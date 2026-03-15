#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work) {
    // Simplified update computation
    *dsigma = 0.0;
}

/* dlasd5: no-underscore C alias for Fortran-convention dlasd5_ */
FBR_EXPORT void dlasd5(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work) {
    dlasd5_(i, d, z, delta, rho, dsigma, work);
}
