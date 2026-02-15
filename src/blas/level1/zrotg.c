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
    double rho = cabs_z(*a);
    if (rho == 0.0) {
        *c = 0.0;
        *s = (double _Complex){1.0, 0.0};
        *a = *b;
    } else {
        double_complex a_scaled = (*a) / rho;
        *c = rho;
        double sigma = rho + cabs_z(*b);
        *s = (*b) / sigma;
        *a = (double _Complex){sigma, 0.0};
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
