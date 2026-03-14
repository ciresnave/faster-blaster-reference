#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CBLAS interface: cblas_dmax(N, X, INCX) */
FBR_EXPORT double cblas_dmax(int n, const double *x, int incx);

/* DMAX - Maximum element (double precision) */

/* Fortran interface: DMAX_(N, X, INCX) */
FBR_EXPORT double dmax_(const int *n_ptr, const double *x, const int *incx_ptr) {
    return cblas_dmax(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_dmax(N, X, INCX) */
FBR_EXPORT double cblas_dmax(int n, const double *x, int incx) {
    if (n <= 0)
        return 0.0;
    
    double max_val = x[0];
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            if (x[i] > max_val)
                max_val = x[i];
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            if (x[ix] > max_val)
                max_val = x[ix];
            ix += incx;
        }
    }
    return max_val;
}

