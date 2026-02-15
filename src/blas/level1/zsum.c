#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <math.h>

/* ZSUM - Sum of vector elements (complex double) */

BLAS_L1_KERNEL
static inline double _Complex zsum_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0)
        return 0.0;
    
    double _Complex sum = 0.0;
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

/* Fortran interface: ZSUM_(N, X, INCX) */
double _Complex zsum_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return zsum_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS interface: cblas_zsum(N, X, INCX) */
double _Complex cblas_zsum(int n, const double _Complex *x, int incx) {
    return zsum_ref(n, x, incx);
}
