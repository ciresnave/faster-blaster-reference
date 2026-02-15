#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* ZPROD - Product of vector elements (complex double) */

BLAS_L1_KERNEL
static inline double _Complex zprod_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0)
        return 1.0;
    
    double _Complex prod = 1.0;
    if (incx == 1) {
        for (int i = 0; i < n; i++) {
            prod *= x[i];
        }
    } else {
        int ix = (incx > 0) ? 0 : (1 - n) * incx;
        for (int i = 0; i < n; i++) {
            prod *= x[ix];
            ix += incx;
        }
    }
    return prod;
}

/* Fortran interface: ZPROD_(N, X, INCX) */
double _Complex zprod_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return zprod_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_zprod(N, X, INCX) */
double _Complex cblas_zprod(int n, const double _Complex *x, int incx) {
    return zprod_ref(n, x, incx);
}
