/* Complex division for reference implementation */
#include "blas_complex.h"
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void cladiv_(float_complex *a, float_complex *b, float_complex *c) {
    float re = __real__(*a);
    float im = __imag__(*a);
    float dre = __real__(*b);
    float dim = __imag__(*b);
    float abs_re = fabsf(dre);
    float abs_im = fabsf(dim);

    if (abs_re == 0.0F && abs_im == 0.0F) {
        __real__(*c) = 0.0F;
        __imag__(*c) = 0.0F;
        return;
    }

    if (abs_re >= abs_im) {
        float ratio = dim / dre;
        float denom = dre + (dim * ratio);
        __real__(*c) = (re + (im * ratio)) / denom;
        __imag__(*c) = (im - (re * ratio)) / denom;
    } else {
        float ratio = dre / dim;
        float denom = dim + (dre * ratio);
        __real__(*c) = ((re * ratio) + im) / denom;
        __imag__(*c) = ((im * ratio) - re) / denom;
    }
}

