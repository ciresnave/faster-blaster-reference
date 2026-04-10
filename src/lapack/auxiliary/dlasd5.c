#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlasd5_(int *i, double *d, double *z, double *delta, double *rho, double *dsigma, double *work) {
    int index = (*i <= 1) ? 0 : 1;
    double rho_term = (*rho > 0.0) ? (*rho * z[index] * z[index]) : 0.0;

    *dsigma = sqrt(d[index] * d[index] + rho_term);
    delta[0] = d[0] - *dsigma;
    delta[1] = d[1] - *dsigma;
    work[0] = d[0] + *dsigma;
    work[1] = d[1] + *dsigma;
}
