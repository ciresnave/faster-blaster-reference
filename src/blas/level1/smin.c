#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SMIN - Minimum element (single precision) */

BLAS_L1_KERNEL
static inline float smin_ref(int n, const float *x, int incx) {
    if (n <= 0)
        return 0.0F;
    
    float min_val = x[0];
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

/* Fortran interface: SMIN_(N, X, INCX) */
FBR_EXPORT float smin_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return smin_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_smin(N, X, INCX) */
FBR_EXPORT float cblas_smin(int n, const float *x, int incx) {
    return smin_ref(n, x, incx);
}

