/* zlarfp - Generate Householder reflector with non-negative beta (complex double precision). */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void zlarfp_(const int *n, double _Complex *alpha, double _Complex *x, const int *incx,
                                      double _Complex *tau) {
    int j;
    double alphi;
    double alphr;
    double beta;
    double xnorm;

    if (*n <= 0) {
        *tau = 0.0 + (0.0 * _Complex_I);
        return;
    }

    xnorm = 0.0;
    for (j = 0; j < *n - 1; ++j) {
        double _Complex value = x[(long)j * (*incx)];
        xnorm += ((__real__ value) * (__real__ value)) + ((__imag__ value) * (__imag__ value));
    }
    xnorm = sqrt(xnorm);
    alphr = (__real__ *alpha);
    alphi = (__imag__ *alpha);

    if (xnorm == 0.0 && alphi == 0.0) {
        if (alphr >= 0.0) {
            *tau = 0.0 + (0.0 * _Complex_I);
        } else {
            *tau = 2.0 + (0.0 * _Complex_I);
            for (j = 0; j < *n - 1; ++j) {
                x[(long)j * (*incx)] = 0.0 + (0.0 * _Complex_I);
            }
            *alpha = -(*alpha);
        }
        return;
    }

    if (xnorm == 0.0) {
        double alpha_abs = hypot(alphr, alphi);
        (__real__ *tau) = 1.0 - (alphr / alpha_abs);
        (__imag__ *tau) = -(alphi / alpha_abs);
        for (j = 0; j < *n - 1; ++j) {
            x[(long)j * (*incx)] = 0.0 + (0.0 * _Complex_I);
        }
        (__real__ *alpha) = alpha_abs;
        (__imag__ *alpha) = 0.0;
        return;
    }

    beta = copysign(hypot(hypot(alphr, alphi), xnorm), alphr);
    {
        double _Complex alpha_shifted = *alpha + beta;

        if (beta < 0.0) {
            beta = -beta;
            *tau = -(alpha_shifted / beta);
        } else {
            double alpha_real_part = (__real__ alpha_shifted);
            double scaled_real = alphi * (alphi / alpha_real_part);
            scaled_real += xnorm * (xnorm / alpha_real_part);
            (__real__ *tau) = scaled_real / beta;
            (__imag__ *tau) = -alphi / beta;
            (__real__ alpha_shifted) = -scaled_real;
            (__imag__ alpha_shifted) = alphi;
        }

        alpha_shifted = (1.0 + (0.0 * _Complex_I)) / alpha_shifted;
        for (j = 0; j < *n - 1; ++j) {
            x[(long)j * (*incx)] *= alpha_shifted;
        }
    }

    (__real__ *alpha) = beta;
    (__imag__ *alpha) = 0.0;
}