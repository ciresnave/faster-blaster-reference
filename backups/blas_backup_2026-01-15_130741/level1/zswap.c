/**
#include "blas_complex.h"
 * @file zswap.c
 * @brief Reference implementation of ZSWAP (Complex double precision swap vectors)
 *
 * ZSWAP: swap x and y
 */
#include <blas_reference.h>

/**
 * Complex double precision swap vectors
 */
BLAS_L1_KERNEL
void zswap_ref(int n, double_complex *x, int incx, double_complex *y, int incy) {
    if (n <= 0) return;
    
    if (incx == 1 && incy == 1) {
        for (int i = 0; i < n; i++) {
            double_complex tmp = x[i];
            x[i] = y[i];
            y[i] = tmp;
        }
    } else {
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);
        
        for (int i = 0; i < n; i++) {
            double_complex tmp = x[ix];
            x[ix] = y[iy];
            y[iy] = tmp;
            ix += incx;
            iy += incy;
        }
    }
}

