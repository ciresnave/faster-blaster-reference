#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CBLAS interface: cblas_zprod(N, X, INCX) */
double _Complex cblas_zprod(int n, const double _Complex *x, int incx);

/* ZPROD - Product of vector elements (complex double) */

/* Fortran interface: ZPROD_(N, X, INCX) */
FBR_EXPORT double _Complex zprod_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return cblas_zprod(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_zprod(N, X, INCX) */
double _Complex cblas_zprod(int n, const double _Complex *x, int incx) {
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

