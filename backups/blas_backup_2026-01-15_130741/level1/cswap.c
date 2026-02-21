/**
#include "blas_complex.h"
 * @file cswap.c
 * @brief Reference implementation of CSWAP (Complex single precision swap vectors)
 *
 * CSWAP: swap x and y
 */
#include <blas_reference.h>

/**
 * Complex single precision swap vectors
 */
BLAS_L1_KERNEL
void cswap_ref(int n, float_complex *x, int incx, float_complex *y, int incy) {
    if (n <= 0) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            float_complex tmp = x[i];
            x[i] = y[i];
            y[i] = tmp;
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            float_complex tmp = x[ix];
            x[ix] = y[iy];
            y[iy] = tmp;
            ix += incx;
            iy += incy;
        }
    }
}

