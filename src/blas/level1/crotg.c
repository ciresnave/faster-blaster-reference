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
    float a_abs = cabsf_c(*a);
    float b_abs = cabsf_c(*b);
    
    if (a_abs == 0.0f && b_abs == 0.0f) {
        *c = 1.0f;
        *s = (float _Complex){0.0f, 0.0f};
        *a = (float _Complex){0.0f, 0.0f};
    } else {
        // Compute r = sqrt(|a|^2 + |b|^2)
        float r = sqrtf(a_abs * a_abs + b_abs * b_abs);
        *c = a_abs / r;
        *s = (*b) / r;
        *a = (float _Complex){r, 0.0f};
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
