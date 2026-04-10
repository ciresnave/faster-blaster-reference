/* Generate Householder reflector with non-negative beta. */
#include "../../../include/blas_attributes.h"
#include <blas_reference.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void dlarfp_(const int *n, double *alpha, double *x, const int *incx, double *tau) {
    int j;
    double beta, eps, savealpha, xnorm;

    if (*n <= 0) {
        *tau = 0.0;
        return;
    }

    xnorm = 0.0;
    for (j = 0; j < *n - 1; j++) {
        double value = x[j * (*incx)];
        xnorm += value * value;
    }
    xnorm = sqrt(xnorm);
    eps = DBL_EPSILON;

    if (xnorm <= eps * fabs(*alpha)) {
        if (*alpha >= 0.0) {
            *tau = 0.0;
        } else {
            *tau = 2.0;
            for (j = 0; j < *n - 1; j++) {
                x[j * (*incx)] = 0.0;
            }
            *alpha = -*alpha;
        }
        return;
    }

    beta = copysign(hypot(*alpha, xnorm), *alpha);
    savealpha = *alpha;
    *alpha += beta;

    if (beta < 0.0) {
        beta = -beta;
        *tau = -(*alpha) / beta;
    } else {
        *alpha = xnorm * (xnorm / (*alpha));
        *tau = (*alpha) / beta;
        *alpha = -(*alpha);
    }

    if (fabs(*tau) <= DBL_MIN) {
        if (savealpha >= 0.0) {
            *tau = 0.0;
        } else {
            *tau = 2.0;
            for (j = 0; j < *n - 1; j++) {
                x[j * (*incx)] = 0.0;
            }
            beta = -savealpha;
        }
    } else {
        double scale = 1.0 / (*alpha);
        for (j = 0; j < *n - 1; j++) {
            x[j * (*incx)] *= scale;
        }
    }

    *alpha = beta;
}
