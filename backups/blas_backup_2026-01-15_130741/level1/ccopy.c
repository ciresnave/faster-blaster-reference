/**
#include "blas_complex.h"
 * @file ccopy.c
 * @brief Reference implementation of CCOPY (Complex single precision copy vector)
 *
 * CCOPY: y := x
 */
#include <blas_reference.h>
#include <string.h>

/**
 * Complex single precision copy vector
 */
BLAS_L1_KERNEL
void ccopy_ref(int n, const float_complex *x, int incx, float_complex *y, int incy) {
    if (n <= 0) return;
    
    if (incx == 1 && incy == 1) {
        memcpy(y, x, n * sizeof(float_complex));
    } else if (incx == incy && incx == -1) {
        int ix = (n - 1);
        int iy = (n - 1);
        for (int i = 0; i < n; i++) {
            y[iy] = x[ix];
            ix--;
            iy--;
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            y[iy] = x[ix];
            ix += incx;
            iy += incy;
        }
    }
}

