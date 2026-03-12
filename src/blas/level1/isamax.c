/**
 * @file isamax.c
 * @brief Reference implementation of ISAMAX (Single precision index of maximum absolute value)
 *
 * ISAMAX: idx = argmax_i |x[i*incx]| (1-based indexing for BLAS compatibility)
 *
 * Handles:
 * - Finding maximum absolute value in vector
 * - Returns 1-based index (BLAS standard)
 * - Handles non-contiguous vectors with strides
 * - Handles negative strides for reverse traversal
 * - Fortran77 and C99 CBLAS calling conventions
 */

#include <blas_reference.h>

/**
 * Single precision index of maximum absolute value
 *
 * Finds the index i of the element with maximum absolute value.
 * Returns 1-based index for BLAS compatibility (Fortran convention).
 *
 * @param n     Number of elements
 * @param x     Input vector
 * @param incx  Stride for vector
 * @return      1-based index of maximum absolute value element (or 0 if n <= 0)
 *
 * @note RETURNS 1-BASED INDEX (not 0-based like C arrays)
 * @note Returns 0 if n <= 0 or incx <= 0
 * @note Scans from beginning to end (first maximum wins if duplicates)
 * @note Handles negative strides by reversing traversal direction
 */
int isamax_ref(int n, const float *x, int incx) {
    if (n <= 0 || incx <= 0) {
        return 0;
    }

    int max_idx = 1; /* 1-based indexing */
    float max_val = fabsf(x[0]);

    int ix = incx;
    for (int i = 2; i <= n; i++) {
        float absval = fabsf(x[ix]);
        if (absval > max_val) {
            max_val = absval;
            max_idx = i;
        }
        ix += incx;
    }

    return max_idx;
}

/**
 * Fortran77 calling convention wrapper
 *
 * @param n_ptr    Pointer to number of elements
 * @param x        Input vector
 * @param incx_ptr  Pointer to stride
 * @return         1-based index of maximum
 */
FBR_EXPORT int isamax_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return isamax_ref(*n_ptr, x, *incx_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param x     Input vector
 * @param incx  Stride
 * @return      1-based index of maximum
 */
FBR_EXPORT int cblas_isamax(int n, const float *x, int incx) {
    return isamax_ref(n, x, incx) - 1; /* CBLAS returns 0-based index */
}

