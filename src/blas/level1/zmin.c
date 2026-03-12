#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* ZMIN - Minimum magnitude element (complex double) */

BLAS_L1_KERNEL
static inline double zmin_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0)
        return 0.0;
    
    double min_mag = cabs(x[0]);
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            double mag = cabs(x[i]);
            if (mag < min_mag)
                min_mag = mag;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            double mag = cabs(x[ix]);
            if (mag < min_mag)
                min_mag = mag;
            ix += incx;
        }
    }
    return min_mag;
}

/* Fortran interface: ZMIN_(N, X, INCX) */
FBR_EXPORT double zmin_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return zmin_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_zmin(N, X, INCX) */
FBR_EXPORT double cblas_zmin(int n, const double _Complex *x, int incx) {
    return zmin_ref(n, x, incx);
}

