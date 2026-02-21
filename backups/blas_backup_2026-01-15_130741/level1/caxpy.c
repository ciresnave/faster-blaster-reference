/**
#include "blas_complex.h"
 * @file caxpy.c
 * @brief Reference implementation of CAXPY (Complex single precision AXPy)
 *
 * CAXPY: y := alpha*x + y (complex single precision)
 */
#include <blas_reference.h>
/* Complex number type for single precision */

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
 * Complex single precision vector y := alpha*x + y
 */
BLAS_L1_KERNEL
void caxpy_ref(int n, float_complex alpha, const float_complex *x, int incx, float_complex *y, int incy) {
    if (n <= 0) return;
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            float_complex prod = cmul_f(alpha, x[i]);
            __real__(y[i]) += __real__(prod);
            __imag__(y[i]) += __imag__(prod);
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            float_complex prod = cmul_f(alpha, x[ix]);
            __real__(y[iy]) += __real__(prod);
            __imag__(y[iy]) += __imag__(prod);
            ix += incx;
            iy += incy;
        }
    }
}

