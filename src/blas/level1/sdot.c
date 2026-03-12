/**
 * @file sdot.c
 * @brief Reference implementation of SDOT (Single precision dot product)
 *
 * SDOT: sum = x^T * y (single precision)
 *
 * Uses Kahan summation for numerical stability and handles:
 * - Contiguous and non-contiguous (strided) vectors
 * - Fortran77 calling convention (pass-by-reference)
 * - C99 CBLAS calling convention (pass-by-value)
 *
 * Compensation Algorithm (Kahan Summation):
 * - Tracks rounding error accumulation
 * - Prevents loss of precision in iterative sum
 * - Critical for dot products with many terms or wide value ranges
 */

#include <blas_reference.h>

/**
 * Single precision dot product using Kahan summation
 *
 * Computes: result = sum_{i=0}^{n-1} x[i*incx] * y[i*incy]
 *
 * @param n         Number of elements
 * @param x         Input vector X (non-owning pointer)
 * @param incx      Stride for X (can be negative for reverse traversal)
 * @param y         Input vector Y (non-owning pointer)
 * @param incy      Stride for Y (can be negative for reverse traversal)
 * @return          Dot product of X and Y
 *
 * @note Uses Kahan summation (compensated summation) for numerical stability
 * @note Handles early exit for n <= 0 (returns 0.0f)
 * @note Bidirectional strides for non-contiguous access patterns
 */
BLAS_L1_KERNEL
float sdot_ref(int n, const float *x, int incx, const float *y, int incy) {
    if (n <= 0) {
        return 0.0f;
    }

    float sum = 0.0f;
    float correction = 0.0f; /* Accumulated rounding error */

    if (incx == 1 && incy == 1) {
        /* Optimized contiguous case: no stride overhead */
        for (int i = 0; i < n; i++) {
            /* Kahan algorithm step:
             * 1. Compute y' = y - correction (adjust input by previous error)
             * 2. Compute t = sum + y' (tentative new sum)
             * 3. Compute correction = (t - sum) - y' (new error)
             * 4. Update sum = t
             */
            float product = x[i] * y[i];
            float y_corrected = product - correction;
            float t = sum + y_corrected;
            correction = (t - sum) - y_corrected;
            sum = t;
        }
    } else {
        /* Strided case: supports negative strides for reverse order */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            float product = x[ix] * y[iy];
            float y_corrected = product - correction;
            float t = sum + y_corrected;
            correction = (t - sum) - y_corrected;
            sum = t;
            ix += incx;
            iy += incy;
        }
    }

    return sum;
}

/**
 * Fortran77 calling convention wrapper
 *
 * Fortran passes all arguments by reference.
 * This wrapper accepts pointer arguments and dereferences them.
 *
 * @param n_ptr     Pointer to number of elements
 * @param x         Input vector X
 * @param incx_ptr  Pointer to stride for X
 * @param y         Input vector Y
 * @param incy_ptr  Pointer to stride for Y
 * @return          Dot product result
 */
FBR_EXPORT float sdot_(const int *n_ptr, const float *x, const int *incx_ptr, const float *y, const int *incy_ptr) {
    return sdot_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * CBLAS uses standard C calling convention (pass-by-value for scalars).
 * This wrapper simply delegates to the reference implementation.
 *
 * @param n     Number of elements
 * @param x     Input vector X
 * @param incx  Stride for X
 * @param y     Input vector Y
 * @param incy  Stride for Y
 * @return      Dot product result
 */
FBR_EXPORT float cblas_sdot(int n, const float *x, int incx, const float *y, int incy) {
    return sdot_ref(n, x, incx, y, incy);
}

