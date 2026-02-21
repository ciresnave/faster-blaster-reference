/**
#include "blas_complex.h"
 * @file zaxpy.c
 * @brief Reference implementation of ZAXPY (Complex double precision AXPy)
 *
 * ZAXPY: y := alpha*x + y (complex double precision)
 */
#include <blas_reference.h>
/* Complex number type for double precision */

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
 * Complex double precision vector y := alpha*x + y
 */
BLAS_L1_KERNEL
void zaxpy_ref(int n, double_complex alpha, const double_complex *x, int incx, double_complex *y, int incy) {
    if (n <= 0) return;
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            double_complex prod = cmul_d(alpha, x[i]);
            __real__(y[i]) += __real__(prod);
            __imag__(y[i]) += __imag__(prod);
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            double_complex prod = cmul_d(alpha, x[ix]);
            __real__(y[iy]) += __real__(prod);
            __imag__(y[iy]) += __imag__(prod);
            ix += incx;
            iy += incy;
        }
    }
}

