/**
 * @file sscal.c
 * @brief Reference implementation of SSCAL (Single precision scale vector)
 *
 * SSCAL: x[i*incx] := alpha * x[i*incx] for i = 0..n-1
 *
 * Handles:
 * - Contiguous vectors (incx=1) - optimized for loop unrolling
 * - Non-contiguous vectors with arbitrary strides
 * - Negative strides for reverse traversal
 * - Special case optimizations (alpha=0, alpha=1)
 * - Fortran77 and C99 CBLAS calling conventions
 */

#include <blas_reference.h>

/**
 * Single precision scale vector
 *
 * Computes: x[i*incx] := alpha * x[i*incx] for i = 0..n-1
 *
 * @param n     Number of elements
 * @param alpha Scaling factor
 * @param x     Vector to scale (modified in-place)
 * @param incx  Stride for vector
 *
 * @note In-place operation: result stored back in x
 * @note Can be negative for reverse traversal
 * @note Stride can be negative for backward processing
 */
BLAS_L1_KERNEL
void sscal_ref(int n, float alpha, float *x, int incx) {
    if (n <= 0) {
        return;
    }

    /* Early exit for alpha=1 (no-op) */
    if (alpha == 1.0F) {
        return;
    }

    if (incx == 1) {
        /* Optimized contiguous case */
        if (alpha == 0.0F) {
            /* Zero out entire vector */
            for (int i = 0; i < n; i++) {
                x[i] = 0.0F;
            }
        } else {
            /* General case */
            for (int i = 0; i < n; i++) {
                x[i] *= alpha;
            }
        }
    } else {
        /* Strided case */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);

        if (alpha == 0.0F) {
            /* Zero out entire vector */
            for (int i = 0; i < n; i++) {
                x[ix] = 0.0F;
                ix += incx;
            }
        } else {
            /* General case */
            for (int i = 0; i < n; i++) {
                x[ix] *= alpha;
                ix += incx;
            }
        }
    }
}

/**
 * Fortran77 calling convention wrapper
 *
 * @param n_ptr    Pointer to number of elements
 * @param alpha_ptr Pointer to scaling factor
 * @param x        Vector to scale
 * @param incx_ptr  Pointer to stride
 */
void sscal_(const int *n_ptr, const float *alpha_ptr, float *x, const int *incx_ptr) {
    sscal_ref(*n_ptr, *alpha_ptr, x, *incx_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param alpha Scaling factor
 * @param x     Vector to scale
 * @param incx  Stride
 */
void cblas_sscal(int n, float alpha, float *x, int incx) {
    sscal_ref(n, alpha, x, incx);
}

