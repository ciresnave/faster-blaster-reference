/* Generate Householder reflector with non-negative beta. */
#include <blas_reference.h>
#include <float.h>

LAPACK_KERNEL FBR_EXPORT void slarfp_(const int *n, float *alpha, float *x, const int *incx, float *tau) {
    int j;
    float beta, eps, savealpha, xnorm;

    if (*n <= 0) {
        *tau = 0.0f;
        return;
    }

    xnorm = 0.0f;
    for (j = 0; j < *n - 1; j++) {
        float value = x[j * (*incx)];
        xnorm += value * value;
    }
    xnorm = sqrtf(xnorm);
    eps = FLT_EPSILON;

    if (xnorm <= eps * fabsf(*alpha)) {
        if (*alpha >= 0.0f) {
            *tau = 0.0f;
        } else {
            *tau = 2.0f;
            for (j = 0; j < *n - 1; j++) {
                x[j * (*incx)] = 0.0f;
            }
            *alpha = -*alpha;
        }
        return;
    }

    beta = copysignf(hypotf(*alpha, xnorm), *alpha);
    savealpha = *alpha;
    *alpha += beta;

    if (beta < 0.0f) {
        beta = -beta;
        *tau = -(*alpha) / beta;
    } else {
        *alpha = xnorm * (xnorm / (*alpha));
        *tau = (*alpha) / beta;
        *alpha = -(*alpha);
    }

    if (fabsf(*tau) <= FLT_MIN) {
        if (savealpha >= 0.0f) {
            *tau = 0.0f;
        } else {
            *tau = 2.0f;
            for (j = 0; j < *n - 1; j++) {
                x[j * (*incx)] = 0.0f;
            }
            beta = -savealpha;
        }
    } else {
        float scale = 1.0f / (*alpha);
        for (j = 0; j < *n - 1; j++) {
            x[j * (*incx)] *= scale;
        }
    }

    *alpha = beta;
}
