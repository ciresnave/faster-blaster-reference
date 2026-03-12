/**
 * @file znrm2.c
 * @brief Reference implementation of ZNRM2 (Double precision Complex Euclidean norm)
 *
 * ZNRM2: result = sqrt(Re(x)^2 + Im(x)^2) = ||x||_2 for complex double vector
 *
 * Handles:
 * - Euclidean norm of complex double-precision vectors
 * - Robust against overflow/underflow using scaled accumulation
 * - Non-contiguous vectors with strides
 * - Fortran77 and C99 CBLAS calling conventions
 *
 * Algorithm (Scaled Accumulation):
 * Prevents overflow when ||x|| is very large and underflow when very small
 * by maintaining a scale factor and sum of normalized squares.
 * Uses single cabs() call per element for magnitude computation.
 */

#include <blas_reference.h>

/**
 * Double precision complex Euclidean norm
 *
 * Computes: result = sqrt(sum_{i=0}^{n-1} (Re(x[i*incx])^2 + Im(x[i*incx])^2))
 *
 * Uses scaled accumulation to safely handle extreme value ranges:
 * - Large vectors that would overflow without scaling
 * - Small vectors that would underflow without scaling
 * - Mixed magnitudes in single vector
 *
 * Employs cabs() for efficient complex magnitude computation,
 * replacing separate real/imaginary calculation structure.
 *
 * @param n     Number of elements
 * @param x     Input complex vector
 * @param incx  Stride for vector (can be negative)
 * @return      Euclidean norm ||x||_2
 *
 * @note Uses scaling to prevent overflow/underflow in intermediate results
 * @note Returns 0.0 if n <= 0 or incx <= 0
 * @note Final computation: scale * sqrt(ssq) is numerically stable
 * @note Stride can be negative for backward traversal
 */
BLAS_L1_KERNEL
double znrm2_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0 || incx <= 0) {
        return 0.0;
    }

    double scale = 0.0; /* Current scale factor */
    double ssq = 1.0;   /* Sum of squares (scaled) */

    if (incx == 1) {
        /* Stride 1: optimized path */
        for (int i = 0; i < n; i++) {
            double absxi = cabs(x[i]); /* Complex magnitude: sqrt(re^2 + im^2) */

            if (absxi > 0.0) {
                if (scale < absxi) {
                    double temp = scale / absxi;
                    ssq = 1.0 + ssq * temp * temp;
                    scale = absxi;
                } else {
                    double temp = absxi / scale;
                    ssq += temp * temp;
                }
            }
        }
    } else {
        /* General stride */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);

        for (int i = 0; i < n; i++) {
            double absxi = cabs(x[ix]); /* Complex magnitude */

            if (absxi > 0.0) {
                if (scale < absxi) {
                    double temp = scale / absxi;
                    ssq = 1.0 + ssq * temp * temp;
                    scale = absxi;
                } else {
                    double temp = absxi / scale;
                    ssq += temp * temp;
                }
            }

            ix += incx;
        }
    }

    return scale * sqrt(ssq);
}

/**
 * Fortran77 calling convention wrapper (with underscore)
 *
 * Fortran passes all arguments by reference.
 *
 * @param n_ptr     Pointer to number of elements
 * @param x         Input complex vector
 * @param incx_ptr  Pointer to stride for vector
 * @return          Euclidean norm ||x||_2
 */
FBR_EXPORT double znrm2_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return znrm2_ref(*n_ptr, x, *incx_ptr);
}

/**
 * Backward compatibility alias
 */
double znrm2(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return znrm2_(n_ptr, x, incx_ptr);
}

/**
 * C99 CBLAS calling convention wrapper
 *
 * @param n     Number of elements
 * @param x     Input complex vector
 * @param incx  Stride for vector
 * @return      Euclidean norm ||x||_2
 */
FBR_EXPORT double cblas_znrm2(int n, const double _Complex *x, int incx) {
    return znrm2_ref(n, x, incx);
}

