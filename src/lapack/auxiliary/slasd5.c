#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slasd5_(int *i, float *d, float *z, float *delta, float *rho, float *dsigma, float *work) {
    int index = (*i <= 1) ? 0 : 1;
    float rho_term = (*rho > 0.0F) ? (*rho * z[index] * z[index]) : 0.0F;

    *dsigma = sqrtf(d[index] * d[index] + rho_term);
    delta[0] = d[0] - *dsigma;
    delta[1] = d[1] - *dsigma;
    work[0] = d[0] + *dsigma;
    work[1] = d[1] + *dsigma;
}
