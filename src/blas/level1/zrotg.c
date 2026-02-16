/**
#include "blas_complex.h"
 * @file zrotg.c
 * @brief ZROTG: compute complex Givens rotation
 */
#include <blas_reference.h>
#include <complex.h>
#include <math.h>


static inline double cabs_z(double_complex z) {
    return sqrt(__real__(z) * __real__(z) + __imag__(z) * __imag__(z));
}
BLAS_L1_KERNEL
void zrotg_ref(double_complex *a, double_complex *b, double *c, double_complex *s) {
    double a_abs = cabs_z(*a);
    double b_abs = cabs_z(*b);
    
    if (a_abs == 0.0 && b_abs == 0.0) {
        *c = 1.0;
        *s = (double _Complex){0.0, 0.0};
        *a = (double _Complex){0.0, 0.0};
    } else {
        // Compute r = sqrt(|a|^2 + |b|^2)
        double r = sqrt(a_abs * a_abs + b_abs * b_abs);
        *c = a_abs / r;
        *s = (*b) / r;
        *a = (double _Complex){r, 0.0};
    }
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
void zrotg_(double_complex *a, double_complex *b, double *c, double_complex *s) {
    zrotg_ref(a, b, c, s);
}

/* CBLAS wrapper: modern pass-by-value convention */
void cblas_zrotg(double_complex *a, double_complex *b, double *c, double_complex *s) {
    zrotg_ref(a, b, c, s);
}
