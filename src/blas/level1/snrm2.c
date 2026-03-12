/**
 * @file snrm2.c
 * @brief Reference implementation of SNRM2 (Single precision Euclidean norm)
 *
 * SNRM2: result = sqrt(x^T * x) = ||x||_2
 *
 * Handles:
 * - Euclidean norm of arbitrary precision vectors
 * - Robust against overflow/underflow using scaled accumulation
 * - Non-contiguous vectors with strides
 * - Fortran77 and C99 CBLAS calling conventions
 *
 * Algorithm (Scaled Accumulation):
 * Prevents overflow when ||x|| is very large and underflow when very small
 * by maintaining a scale factor and sum of normalized squares.
 */

#include <blas_reference.h>

/**
 * Single precision Euclidean norm
 *
 * Computes: result = sqrt(sum_{i=0}^{n-1} x[i*incx]^2)
 *
 * Uses scaled accumulation to safely handle extreme value ranges:
 * - Large vectors that would overflow without scaling
 * - Small vectors that would underflow without scaling
 * - Mixed magnitudes in single vector
 *
 * @param n     Number of elements
 * @param x     Input vector
 * @param incx  Stride for vector
 * @return      Euclidean norm ||x||_2
 *
 * @note Uses scaling to prevent overflow/underflow in intermediate results
 * @note Returns 0.0f if n <= 0 or incx <= 0
 * @note Final computation: scale * sqrt(ssq) is numerically stable
 * @note Stride can be negative for backward traversal
 */
BLAS_L1_KERNEL
float snrm2_ref(int n, const float *x, int incx) {
    if (n <= 0 || incx <= 0) {
        return 0.0F;
    }

    float scale = 0.0F; /* Current scale factor */
    float ssq = 0.0F;   /* Sum of squares (scaled) */
    int ix = 0;

    for (int i = 0; i < n; i++) {
        float absxi = fabsf(x[ix]);

        if (absxi > 0.0F) {
            if (scale < absxi) {
                /* Rescale upward: update ssq = (scale/absxi)^2 * ssq + 1 */
                float ratio = scale / absxi;
                ssq = 1.0F + ssq * ratio * ratio;
                scale = absxi;
            } else {
                /* Add to accumulator: ssq += (absxi/scale)^2 */
                float ratio = absxi / scale;
                ssq += ratio * ratio;
            }
        }

        ix += incx;
    }

    return scale * sqrtf(ssq);
}

/**
 * Fortran77 calling convention wrapper
 *
 * @param n_ptr    Pointer to number of elements
 * @param x        Input vector
 * @param incx_ptr  Pointer to stride
 * @return         Euclidean norm
 */
FBR_EXPORT float snrm2_(const int *n_ptr, const float *x, const int *incx_ptr) {
    return snrm2_ref(*n_ptr, x, *incx_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param x     Input vector
 * @param incx  Stride
 * @return      Euclidean norm
 */
FBR_EXPORT float cblas_snrm2(int n, const float *x, int incx) {
    return snrm2_ref(n, x, incx);
}

