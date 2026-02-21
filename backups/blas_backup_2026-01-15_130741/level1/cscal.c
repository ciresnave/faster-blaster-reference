/**
#include "blas_complex.h"
 * @file cscal.c
 * @brief Reference implementation of CSCAL (Complex single precision scale vector)
 *
 * CSCAL: x := alpha * x (complex)
 */
#include <blas_reference.h>

/**
 * Complex single precision multiplication
 */
static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
/**
 * Complex single precision scale vector
 */
BLAS_L1_KERNEL
void cscal_ref(int n, float_complex alpha, float_complex *x, int incx) {
    if (n <= 0) return;
    
    if (incx == 1) {
        for (int i = 0; i < n; i++) {
            x[i] = cmul_f(alpha, x[i]);
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        for (int i = 0; i < n; i++) {
            x[ix] = cmul_f(alpha, x[ix]);
            ix += incx;
        }
    }
}

