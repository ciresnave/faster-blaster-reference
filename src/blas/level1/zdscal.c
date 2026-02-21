/**
#include "blas_complex.h"
 * @file zdscal.c
 * @brief ZDSCAL: x := alpha*x (complex vector scaled by real scalar)
 */
#include <blas_reference.h>

void zdscal_ref(int n, double alpha, double_complex *x, int incx) {
    if (n <= 0 || alpha == 1.0) return;
    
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
void zdscal_(const int *n_ptr, const double *alpha_ptr, double_complex *x, const int *incx_ptr) {
    zdscal_ref(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
void cblas_zdscal(int n, double alpha, double_complex *x, int incx) {
    zdscal_ref(n, alpha, x, incx);
}

