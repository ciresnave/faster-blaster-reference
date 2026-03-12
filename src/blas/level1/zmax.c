#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* ZMAX - Maximum magnitude element (complex double) */

BLAS_L1_KERNEL
static inline double zmax_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0)
        return 0.0;
    
    double max_mag = cabs(x[0]);
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            double mag = cabs(x[i]);
            if (mag > max_mag)
                max_mag = mag;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            double mag = cabs(x[ix]);
            if (mag > max_mag)
                max_mag = mag;
            ix += incx;
        }
    }
    return max_mag;
}

/* Fortran interface: ZMAX_(N, X, INCX) */
FBR_EXPORT double zmax_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return zmax_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_zmax(N, X, INCX) */
FBR_EXPORT double cblas_zmax(int n, const double _Complex *x, int incx) {
    return zmax_ref(n, x, incx);
}

