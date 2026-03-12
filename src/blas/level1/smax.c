#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SMAX - Maximum element (single precision) */

BLAS_L1_KERNEL
static inline float smax_ref(int n, const float *x, int incx) {
    if (n <= 0)
        return 0.0F;
    
    float max_val = x[0];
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

/* Fortran interface: SMAX_(N, X, INCX) */
FBR_EXPORT float smax_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return smax_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_smax(N, X, INCX) */
FBR_EXPORT float cblas_smax(int n, const float *x, int incx) {
    return smax_ref(n, x, incx);
}

