#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CBLAS interface: cblas_dprod(N, X, INCX) */
FBR_EXPORT double cblas_dprod(int n, const double *x, int incx);

/* DPROD - Product of vector elements (double precision) */

/* Fortran interface: DPROD_(N, X, INCX) */
FBR_EXPORT double dprod_(const int *n_ptr, const double *x, const int *incx_ptr) {
    return cblas_dprod(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_dprod(N, X, INCX) */
FBR_EXPORT double cblas_dprod(int n, const double *x, int incx) {
    if (n <= 0)
        return 1.0;
    
    double prod = 1.0;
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

