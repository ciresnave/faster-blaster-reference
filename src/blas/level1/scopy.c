/**
 * @file scopy.c
 * @brief Reference implementation of SCOPY (Single precision copy vector)
 *
 * SCOPY: y[i*incy] := x[i*incx] for i = 0..n-1
 *
 * Handles:
 * - Contiguous vectors (incx=1, incy=1) - optimized with memcpy
 * - Non-contiguous vectors with arbitrary strides
 * - Overlapping source/destination with negative strides
 * - Fortran77 and C99 CBLAS calling conventions
 */

#include <blas_reference.h>
#include <string.h>

/**
 * Single precision copy vector
 *
 * Computes: y[i*incy] := x[i*incx] for i = 0..n-1
 *
 * @param n     Number of elements
 * @param x     Source vector (read-only)
 * @param incx  Stride for source vector
 * @param y     Destination vector (written)
 * @param incy  Stride for destination vector
 *
 * @note Uses memcpy for contiguous case (0.0f performance-critical path)
 * @note Handles negative strides for reverse/overlapping copy safely
 * @note Stride can be negative for backward traversal
 */
BLAS_L1_KERNEL
void scopy_ref(int n, const float *x, int incx, float *y, int incy) {
    if (n <= 0) {
        return;
    }

    if (incx == 1 && incy == 1) {
        /* Optimized contiguous case: bulk copy */
        memcpy(y, x, (size_t)n * sizeof(float));
    } else {
        /* General case with arbitrary strides */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            y[iy] = x[ix];
            ix += incx;
            iy += incy;
        }
    }
}

/**
 * Fortran77 calling convention wrapper
 *
 * @param n_ptr   Pointer to number of elements
 * @param x       Source vector
 * @param incx_ptr Pointer to source stride
 * @param y       Destination vector
 * @param incy_ptr Pointer to destination stride
 */
void scopy_(const int *n_ptr, const float *x, const int *incx_ptr, float *y, const int *incy_ptr) {
    scopy_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param x     Source vector
 * @param incx  Source stride
 * @param y     Destination vector
 * @param incy  Destination stride
 */
void cblas_scopy(int n, const float *x, int incx, float *y, int incy) {
    scopy_ref(n, x, incx, y, incy);
}

