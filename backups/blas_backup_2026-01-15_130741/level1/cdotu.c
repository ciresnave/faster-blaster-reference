/**
#include "blas_complex.h"
 * @file cdotu.c
 * @brief Reference implementation of CDOTU (Complex single precision DOT Unconjugated)
 *
 * CDOTU: x^T  y (complex single precision)
 * Computes the dot product of two complex vectors WITHOUT conjugation.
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
 * Complex single precision unconjugated dot product: x^T  y
 * 
 * @param n Number of elements
 * @param x Input vector x
 * @param incx Stride for x
 * @param y Input vector y
 * @param incy Stride for y
 * @return Dot product of x and y (no conjugation)
 */
BLAS_L1_KERNEL
float_complex cdotu_ref(int n, const float_complex *x, int incx, const float_complex *y, int incy) {
    float _Complex result; __real__(result) = 0.0f; __imag__(result) = 0.0f ;
    
    if (n <= 0) return result;
    
    if (incx == 1 && incy == 1) {
        /* Stride 1: optimized path */
        for (int i = 0; i < n; i++) {
            float_complex prod = cmul_f(x[i], y[i]);
            __real__(result) += __real__(prod);
            __imag__(result) += __imag__(prod);
        }
    } else {
        /* General stride */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            float_complex prod = cmul_f(x[ix], y[iy]);
            __real__(result) += __real__(prod);
            __imag__(result) += __imag__(prod);
            ix += incx;
            iy += incy;
        }
    }
    
    return result;
}

