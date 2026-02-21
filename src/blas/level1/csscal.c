/**
#include "blas_complex.h"
 * @file csscal.c
 * @brief CSSCAL: x := alpha*x (complex vector scaled by real scalar)
 */
#include <blas_reference.h>

void csscal_ref(int n, float alpha, float_complex *x, int incx) {
    if (n <= 0 || alpha == 1.0f) return;
    
    if (incx == 1) {
        for (int i = 0; i < n; i++) {
            __real__(x[i]) *= alpha;
            __imag__(x[i]) *= alpha;
        }
    } else {
        int ix = 0;
        for (int i = 0; i < n; i++) {
            __real__(x[ix]) *= alpha;
            __imag__(x[ix]) *= alpha;
            ix += incx;
        }
    }
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
void csscal_(const int *n_ptr, const float *alpha_ptr, float_complex *x, const int *incx_ptr) {
    csscal_ref(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
void cblas_csscal(int n, float alpha, float_complex *x, int incx) {
    csscal_ref(n, alpha, x, incx);
}

