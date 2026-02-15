#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* CSUM - Sum of vector elements (complex single) */

BLAS_L1_KERNEL
static inline float _Complex csum_ref(int n, const float _Complex *x, int incx) {
    if (n <= 0)
        return 0.0F;
    
    float _Complex sum = 0.0F;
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

/* Fortran interface: CSUM_(N, X, INCX) */
float _Complex csum_(const int *n_ptr, const float _Complex *x, const int *incx_ptr) {
    return csum_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_csum(N, X, INCX) */
float _Complex cblas_csum(int n, const float _Complex *x, int incx) {
    return csum_ref(n, x, incx);
}
