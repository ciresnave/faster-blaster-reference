/**
#include "blas_complex.h"
 * @file crotg.c
 * @brief CROTG: compute complex Givens rotation
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>


static inline float cabsf_c(float_complex z) {
    return sqrtf(__real__(z) * __real__(z) + __imag__(z) * __imag__(z));
}
BLAS_L1_KERNEL
void crotg_ref(float_complex *a, float_complex *b, float *c, float_complex *s) {
    float rho = cabsf_c(*a);
    if (rho == 0.0f) {
        *c = 0.0f;
        *s = (float _Complex){1.0f, 0.0f};
        *a = *b;
    } else {
        float_complex a_scaled = (*a) / rho;
        *c = rho;
        float sigma = rho + cabsf_c(*b);
        *s = (*b) / sigma;
        *a = (float _Complex){sigma, 0.0f};
    }
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
void crotg_(float_complex *a, float_complex *b, float *c, float_complex *s) {
    crotg_ref(a, b, c, s);
}

/* CBLAS wrapper: modern pass-by-value convention */
void cblas_crotg(float_complex *a, float_complex *b, float *c, float_complex *s) {
    crotg_ref(a, b, c, s);
}
