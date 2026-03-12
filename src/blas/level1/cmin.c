#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* CMIN - Minimum magnitude element (complex single) */

BLAS_L1_KERNEL
static inline float cmin_ref(int n, const float _Complex *x, int incx) {
    if (n <= 0)
        return 0.0F;
    
    float min_mag = cabsf(x[0]);
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            float mag = cabsf(x[i]);
            if (mag < min_mag)
                min_mag = mag;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            float mag = cabsf(x[ix]);
            if (mag < min_mag)
                min_mag = mag;
            ix += incx;
        }
    }
    return min_mag;
}

/* Fortran interface: CMIN_(N, X, INCX) */
FBR_EXPORT float cmin_(const int *n_ptr, const float _Complex *x, const int *incx_ptr) {
    return cmin_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_cmin(N, X, INCX) */
FBR_EXPORT float cblas_cmin(int n, const float _Complex *x, int incx) {
    return cmin_ref(n, x, incx);
}

