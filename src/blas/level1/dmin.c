#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* DMIN - Minimum element (double precision) */

BLAS_L1_KERNEL
static inline double dmin_ref(int n, const double *x, int incx) {
    if (n <= 0)
        return 0.0;
    
    double min_val = x[0];
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            if (x[i] < min_val)
                min_val = x[i];
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            if (x[ix] < min_val)
                min_val = x[ix];
            ix += incx;
        }
    }
    return min_val;
}

/* Fortran interface: DMIN_(N, X, INCX) */
FBR_EXPORT double dmin_(const int *n_ptr, const double *x, const int *incx_ptr) {
    return dmin_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_dmin(N, X, INCX) */
FBR_EXPORT double cblas_dmin(int n, const double *x, int incx) {
    return dmin_ref(n, x, incx);
}

