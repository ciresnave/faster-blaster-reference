#include <complex.h>
#include <blas_reference.h>
#include <math.h>
LAPACK_AUX void zlarfg_(int *n, double _Complex *alpha, double _Complex *x, int *incx, double _Complex *tau) {
    int nn = *n;
    if (nn <= 1) {
        *tau = 0.0;
        return;
    }

    double xnorm = 0.0;
    int inc = *incx;
    int ix = 0;
    for (int i = 0; i < nn - 1; i++) {
        double temp = cabs(x[ix]);
        xnorm += temp * temp;
        ix += inc;
    }
    xnorm = sqrt(xnorm);

    if (xnorm == 0.0) {
        *tau = 0.0;
    } else {
        double beta = -cabs(*alpha) - xnorm;
        double safmin = 1e-308;
        double _Complex tau_val = (beta - *alpha) / beta;
        ix = 0;
        for (int i = 0; i < nn - 1; i++) {
            x[ix] = x[ix] / (*alpha - beta);
            ix += inc;
        }
        *alpha = beta;
        *tau = tau_val;
    }
}
