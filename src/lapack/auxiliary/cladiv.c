/* Complex division for reference implementation */
#include "blas_complex.h"
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void cladiv_(float_complex *a, float_complex *b, float_complex *c) {
    // c = a / b using complex division
    float re = __real__(*a), im = __imag__(*a);
    float dre = __real__(*b), dim = __imag__(*b);

    float denom = dre * dre + dim * dim;
    if (denom == 0.0f) {
        __real__(*c) = 0.0f;
        __imag__(*c) = 0.0f;
        return;
    }

    __real__(*c) = (re * dre + im * dim) / denom;
    __imag__(*c) = (im * dre - re * dim) / denom;
}
