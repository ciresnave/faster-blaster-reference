#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* CPROD - Product of vector elements (complex single) */

BLAS_L1_KERNEL
static inline float _Complex cprod_ref(int n, const float _Complex *x, int incx) {
    if (n <= 0)
        return 1.0F;
    
    float _Complex prod = 1.0F;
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

/* Fortran interface: CPROD_(N, X, INCX) */
float _Complex cprod_(const int *n_ptr, const float _Complex *x, const int *incx_ptr) {
    return cprod_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_cprod(N, X, INCX) */
float _Complex cblas_cprod(int n, const float _Complex *x, int incx) {
    return cprod_ref(n, x, incx);
}
