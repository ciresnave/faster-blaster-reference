/* clarfp - Generate Householder reflector with non-negative beta (complex single precision). */
#include <blas_reference.h>

LAPACK_KERNEL FBR_EXPORT void clarfp_(const int *n, float _Complex *alpha, float _Complex *x, const int *incx,
                                      float _Complex *tau) {
    int j;
    float alphi;
    float alphr;
    float beta;
    float xnorm;

    if (*n <= 0) {
        *tau = 0.0F + (0.0F * _Complex_I);
        return;
    }

    xnorm = 0.0F;
    for (j = 0; j < *n - 1; ++j) {
        float _Complex value = x[(long)j * (*incx)];
        xnorm += ((__real__ value) * (__real__ value)) + ((__imag__ value) * (__imag__ value));
    }
    xnorm = sqrtf(xnorm);
    alphr = (__real__ *alpha);
    alphi = (__imag__ *alpha);

    if (xnorm == 0.0F && alphi == 0.0F) {
        if (alphr >= 0.0F) {
            *tau = 0.0F + (0.0F * _Complex_I);
        } else {
            *tau = 2.0F + (0.0F * _Complex_I);
            for (j = 0; j < *n - 1; ++j) {
                x[(long)j * (*incx)] = 0.0F + (0.0F * _Complex_I);
            }
            *alpha = -(*alpha);
        }
        return;
    }

    if (xnorm == 0.0F) {
        float alpha_abs = hypotf(alphr, alphi);
        (__real__ *tau) = 1.0F - (alphr / alpha_abs);
        (__imag__ *tau) = -(alphi / alpha_abs);
        for (j = 0; j < *n - 1; ++j) {
            x[(long)j * (*incx)] = 0.0F + (0.0F * _Complex_I);
        }
        (__real__ *alpha) = alpha_abs;
        (__imag__ *alpha) = 0.0F;
        return;
    }

    beta = copysignf(hypotf(hypotf(alphr, alphi), xnorm), alphr);
    {
        float _Complex alpha_shifted = *alpha + beta;

        if (beta < 0.0F) {
            beta = -beta;
            *tau = -(alpha_shifted / beta);
        } else {
            float alpha_real_part = (__real__ alpha_shifted);
            float scaled_real = alphi * (alphi / alpha_real_part);
            scaled_real += xnorm * (xnorm / alpha_real_part);
            (__real__ *tau) = scaled_real / beta;
            (__imag__ *tau) = -alphi / beta;
            (__real__ alpha_shifted) = -scaled_real;
            (__imag__ alpha_shifted) = alphi;
        }

        alpha_shifted = (1.0F + (0.0F * _Complex_I)) / alpha_shifted;
        for (j = 0; j < *n - 1; ++j) {
            x[(long)j * (*incx)] *= alpha_shifted;
        }
    }

    (__real__ *alpha) = beta;
    (__imag__ *alpha) = 0.0F;
}