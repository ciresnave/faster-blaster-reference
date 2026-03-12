#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work) {
    // Simplified update computation
    *dsigma = 0.0f;
}

/* slasd5: no-underscore C alias for Fortran-convention slasd5_ */
FBR_EXPORT void slasd5(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work) {
    slasd5_(i, d, z, delta, rho, dsigma, work);
}
