#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/* SPROD - Product of vector elements (single precision) */

BLAS_L1_KERNEL
static inline float sprod_ref(int n, const float *x, int incx) {
    if (n <= 0)
        return 1.0F;
    
    float prod = 1.0F;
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

/* Fortran interface: SPROD_(N, X, INCX) */
FBR_EXPORT float sprod_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return sprod_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_sprod(N, X, INCX) */
FBR_EXPORT float cblas_sprod(int n, const float *x, int incx) {
    return sprod_ref(n, x, incx);
}

