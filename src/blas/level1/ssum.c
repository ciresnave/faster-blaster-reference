#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SSUM - Sum of vector elements (single precision) */

BLAS_L1_KERNEL
static inline float ssum_ref(int n, const float *x, int incx) {
    if (n <= 0)
        return 0.0f;
    
    float sum = 0.0f;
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

/* Fortran interface: SSUM_(N, X, INCX) */
FBR_EXPORT float ssum_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return ssum_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_ssum(N, X, INCX) */
FBR_EXPORT float cblas_ssum(int n, const float *x, int incx) {
    return ssum_ref(n, x, incx);
}

