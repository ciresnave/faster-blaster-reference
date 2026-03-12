/**
 * @file cdotu.c
 * @brief Reference implementation of CDOTU (Complex single precision DOT Unconjugated)
 *
 * CDOTU: x^T * y (complex single precision)
 * Computes the dot product of two complex vectors WITHOUT conjugation of x.
 * Uses Kahan summation for numerical stability with complex arithmetic.
 *
 * Handles:
 * - Unconjugated complex dot product: result = sum(x[i] * y[i])
 * - Kahan summation tracking real and imaginary components separately
 * - Non-contiguous vectors with strides
 * - Fortran77 and C99 CBLAS calling conventions
 */

#include <blas_reference.h>

/**
 * Complex single precision unconjugated dot product with Kahan summation
 *
 * Computes: result = sum_{i=0}^{n-1} x[i*incx] * y[i*incy]
 * Uses separate Kahan compensation for real and imaginary parts for high accuracy.
 *
 * Complex multiplication: (xr + i*xi) * (yr + i*yi) = (xr*yr - xi*yi) + i*(xr*yi + xi*yr)
 *
 * @param n Number of elements
 * @param x Input vector x (complex single)
 * @param incx Stride for x (can be negative)
 * @param y Input vector y (complex single)
 * @param incy Stride for y (can be negative)
 * @return Dot product of x and y (no conjugation)
 */
BLAS_L1_KERNEL
float _Complex cdotu_ref(int n, const float _Complex *x, int incx, const float _Complex *y, int incy) {
    if (n <= 0) {
        return 0.0F;
    }

    float sum_real = 0.0F;
    float corr_real = 0.0F;
    float sum_imag = 0.0F;
    float corr_imag = 0.0F;

    if (incx == 1 && incy == 1) {
        /* Stride 1: optimized path */
        for (int i = 0; i < n; i++) {
            /* Complex multiply: x[i] * y[i] */
            float xr = __real__(x[i]);
            float xi = __imag__(x[i]);
            float yr = __real__(y[i]);
            float yi = __imag__(y[i]);

            float prod_real = xr * yr - xi * yi;
            float prod_imag = xr * yi + xi * yr;

            /* Kahan summation for real part */
            float y_corr_r = prod_real - corr_real;
            float t_r = sum_real + y_corr_r;
            corr_real = (t_r - sum_real) - y_corr_r;
            sum_real = t_r;

            /* Kahan summation for imaginary part */
            float y_corr_i = prod_imag - corr_imag;
            float t_i = sum_imag + y_corr_i;
            corr_imag = (t_i - sum_imag) - y_corr_i;
            sum_imag = t_i;
        }
    } else {
        /* General stride */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            /* Complex multiply: x[ix] * y[iy] */
            float xr = __real__(x[ix]);
            float xi = __imag__(x[ix]);
            float yr = __real__(y[iy]);
            float yi = __imag__(y[iy]);

            float prod_real = xr * yr - xi * yi;
            float prod_imag = xr * yi + xi * yr;

            /* Kahan summation for real part */
            float y_corr_r = prod_real - corr_real;
            float t_r = sum_real + y_corr_r;
            corr_real = (t_r - sum_real) - y_corr_r;
            sum_real = t_r;

            /* Kahan summation for imaginary part */
            float y_corr_i = prod_imag - corr_imag;
            float t_i = sum_imag + y_corr_i;
            corr_imag = (t_i - sum_imag) - y_corr_i;
            sum_imag = t_i;

            ix += incx;
            iy += incy;
        }
    }

    /* Build complex result: sum_real + i*sum_imag */
    float _Complex result = (float _Complex){sum_real, sum_imag};
    return result;
}

/**
 * Fortran77 calling convention wrapper
 *
 * Fortran passes all arguments by reference.
 *
 * @param n_ptr     Pointer to number of elements
 * @param x         Input vector x
 * @param incx_ptr  Pointer to stride for x
 * @param y         Input vector y
 * @param incy_ptr  Pointer to stride for y
 * @return          Dot product result
 */
FBR_EXPORT float _Complex cdotu_(const int *n_ptr, const float _Complex *x, const int *incx_ptr, const float _Complex *y,
                      const int *incy_ptr) {
    return cdotu_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

/* Backward compatibility alias */
float _Complex cdotu(const int *n_ptr, const float _Complex *x, const int *incx_ptr, const float _Complex *y,
                     const int *incy_ptr) {
    return cdotu_(n_ptr, x, incx_ptr, y, incy_ptr);
}

/**
 * CBLAS calling convention wrapper (hidden-pointer output)
 *
 * faster-blaster's vtable uses void (*)(result*, n, x, incx, y, incy) —
 * the "sub" / hidden-pointer convention for complex DOT operations.
 *
 * @param result  Output pointer for dot product result
 * @param n       Number of elements
 * @param x       Input vector x
 * @param incx    Stride for x
 * @param y       Input vector y
 * @param incy    Stride for y
 */
void cblas_cdotu(float _Complex *result, int n, const float _Complex *x, int incx, const float _Complex *y, int incy) {
    *result = cdotu_ref(n, x, incx, y, incy);
}

