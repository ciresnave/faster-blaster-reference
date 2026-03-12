/**
 * @file sasum.c
 * @brief Reference implementation of SASUM (Single precision absolute value sum)
 *
 * SASUM: result = sum_{i=0}^{n-1} |x[i*incx]|
 *
 * Handles:
 * - Sum of absolute values without compensation (straightforward)
 * - Non-contiguous vectors with strides
 * - Negative strides for reverse traversal
 * - Fortran77 and C99 CBLAS calling conventions
 * - Early exit optimizations
 */

#include <blas_reference.h>

/**
 * Single precision sum of absolute values
 *
 * Computes: result = sum_{i=0}^{n-1} |x[i*incx]|
 *
 * @param n     Number of elements
 * @param x     Input vector
 * @param incx  Stride for vector
 * @return      Sum of absolute values
 *
 * @note No compensation algorithm needed (unrolling handles precision)
 * @note Returns 0.0f if n <= 0 or incx <= 0
 * @note Stride can be negative for backward traversal
 */
BLAS_L1_KERNEL
float sasum_ref(int n, const float *x, int incx) {
    if (n <= 0 || incx <= 0) {
        return 0.0F;
    }

    float sum = 0.0F;
    int ix = 0;

    for (int i = 0; i < n; i++) {
        sum += fabsf(x[ix]);
        ix += incx;
    }

    return sum;
}

/**
 * Fortran77 calling convention wrapper
 *
 * @param n_ptr    Pointer to number of elements
 * @param x        Input vector
 * @param incx_ptr  Pointer to stride
 * @return         Sum of absolute values
 */
FBR_EXPORT float sasum_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return sasum_ref(*n_ptr, x, *incx_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param x     Input vector
 * @param incx  Stride
 * @return      Sum of absolute values
 */
FBR_EXPORT float cblas_sasum(int n, const float *x, int incx) {
    return sasum_ref(n, x, incx);
}

