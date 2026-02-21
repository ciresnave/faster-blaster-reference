/**
#include "blas_complex.h"
 * @file zscal.c
 * @brief Reference implementation of ZSCAL (Complex double precision scale vector)
 *
 * ZSCAL: x := alpha * x (complex)
 */
#include <blas_reference.h>

/**
 * Complex double precision multiplication
 */
static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
/**
 * Complex double precision scale vector
 */
BLAS_L1_KERNEL
void zscal_ref(int n, double_complex alpha, double_complex *x, int incx) {
    if (n <= 0) return;
    
    if (incx == 1) {
        for (int i = 0; i < n; i++) {
            x[i] = cmul_d(alpha, x[i]);
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        for (int i = 0; i < n; i++) {
            x[ix] = cmul_d(alpha, x[ix]);
            ix += incx;
        }
    }
}

