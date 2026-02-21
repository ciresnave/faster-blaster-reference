/**
 * @file sswap.c
 * @brief Reference implementation of SSWAP (Single precision swap vectors)
 *
 * SSWAP: swap x and y in-place
 *
 * Handles:
 * - Contiguous vectors (incx=1, incy=1)
 * - Non-contiguous vectors with arbitrary strides
 * - Negative strides for reverse/overlapping swap
 * - Fortran77 and C99 CBLAS calling conventions
 */

#include <blas_reference.h>

/**
 * Single precision swap vectors
 *
 * Swaps: x[i*incx] ↔ y[i*incy] for i = 0..n-1
 *
 * @param n     Number of elements
 * @param x     First vector (modified in-place)
 * @param incx  Stride for first vector
 * @param y     Second vector (modified in-place)
 * @param incy  Stride for second vector
 *
 * @note Both vectors modified in-place
 * @note Strides can be negative for backward traversal
 * @note Safe for overlapping arrays when strides are handled correctly
 */
BLAS_L1_KERNEL
void sswap_ref(int n, float *x, int incx, float *y, int incy) {
    if (n <= 0) {
        return;
    }

    if (incx == 1 && incy == 1) {
        /* Optimized contiguous case */
        for (int i = 0; i < n; i++) {
            float tmp = x[i];
            x[i] = y[i];
            y[i] = tmp;
        }
    } else {
        /* Strided case */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            float tmp = x[ix];
            x[ix] = y[iy];
            y[iy] = tmp;
            ix += incx;
            iy += incy;
        }
    }
}

/**
 * Fortran77 calling convention wrapper
 *
 * @param n_ptr    Pointer to number of elements
 * @param x        First vector
 * @param incx_ptr  Pointer to first stride
 * @param y        Second vector
 * @param incy_ptr  Pointer to second stride
 */
void sswap_(const int *n_ptr, float *x, const int *incx_ptr, float *y, const int *incy_ptr) {
    sswap_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param x     First vector
 * @param incx  First stride
 * @param y     Second vector
 * @param incy  Second stride
 */
void cblas_sswap(int n, float *x, int incx, float *y, int incy) {
    sswap_ref(n, x, incx, y, incy);
}

