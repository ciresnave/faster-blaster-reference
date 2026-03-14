#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CBLAS interface: cblas_dsum(N, X, INCX) */
FBR_EXPORT double cblas_dsum(int n, const double *x, int incx);

/* DSUM - Sum of vector elements (double precision) */

/* Fortran interface: DSUM_(N, X, INCX) */
FBR_EXPORT double dsum_(const int *n_ptr, const double *x, const int *incx_ptr) {
    return cblas_dsum(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_dsum(N, X, INCX) */
FBR_EXPORT double cblas_dsum(int n, const double *x, int incx) {
    if (n <= 0)
        return 0.0;
    
    double sum = 0.0;
    if (incx == 1) {
        for (int i = 0; i < n; i++) {
            sum += x[i];
        }
    } else {
        int ix = (incx > 0) ? 0 : (1 - n) * incx;
        for (int i = 0; i < n; i++) {
            sum += x[ix];
            ix += incx;
        }
    }
    return sum;
}

