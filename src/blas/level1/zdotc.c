/**
 * @file zdotc.c
 * @brief Reference implementation of ZDOTC (Complex double precision DOT Conjugated)
 *
 * ZDOTC: conj(x)^T * y (complex double precision)
 * Computes the dot product of two complex vectors WITH conjugation of x.
 * Uses Kahan summation for numerical stability with complex arithmetic.
 *
 * Handles:
 * - Conjugated complex dot product: result = sum(conj(x[i]) * y[i])
 * - Kahan summation tracking real and imaginary components separately
 * - Non-contiguous vectors with strides
 * - Fortran77 and C99 CBLAS calling conventions
 *
 * Conjugation formula:
 * conj(x) = xr - i*xi
 * conj(x) * y = (xr - i*xi) * (yr + i*yi) = (xr*yr + xi*yi) + i*(xr*yi - xi*yr)
 *
 * Note: Unlike unconjugated, the real part ADDS the imaginary products,
 * and the imaginary part SUBTRACTS them.
 */

#include <blas_reference.h>

/**
 * Complex double precision conjugated dot product with Kahan summation
 *
 * Computes: result = sum_{i=0}^{n-1} conj(x[i*incx]) * y[i*incy]
 * Uses separate Kahan compensation for real and imaginary parts for high accuracy.
 *
 * Conjugate multiply: conj(xr + i*xi) * (yr + i*yi)
 *                   = (xr - i*xi) * (yr + i*yi)
 *                   = (xr*yr + xi*yi) + i*(xr*yi - xi*yr)
 *
 * Key difference from ZDOTU:
 * - Real part: xr*yr + xi*yi (ADDITION, not subtraction)
 * - Imag part: xr*yi - xi*yr (SUBTRACTION of xi*yr)
 *
 * @param n Number of elements
 * @param x Input vector x (complex double) - gets conjugated
 * @param incx Stride for x (can be negative)
 * @param y Input vector y (complex double)
 * @param incy Stride for y (can be negative)
 * @return Conjugate dot product of x and y
 */
BLAS_L1_KERNEL
double _Complex zdotc_ref(int n, const double _Complex *x, int incx, const double _Complex *y, int incy) {
    if (n <= 0) {
        return 0.0;
    }

    double sum_real = 0.0;
    double corr_real = 0.0;
    double sum_imag = 0.0;
    double corr_imag = 0.0;

    if (incx == 1 && incy == 1) {
        /* Stride 1: optimized path */
        for (int i = 0; i < n; i++) {
            /* Conjugate multiply: conj(x[i]) * y[i] */
            double xr = __real__(x[i]);
            double xi = __imag__(x[i]);
            double yr = __real__(y[i]);
            double yi = __imag__(y[i]);

            /* Conjugate formula: (xr - i*xi) * (yr + i*yi)
             * Real: xr*yr - (-xi)*yi = xr*yr + xi*yi
             * Imag: xr*yi + (-xi)*yr = xr*yi - xi*yr
             */
            double prod_real = xr * yr + xi * yi; /* Note: ADDITION of xi*yi */
            double prod_imag = xr * yi - xi * yr; /* Note: SUBTRACTION of xi*yr */

            /* Kahan summation for real part */
            double y_corr_r = prod_real - corr_real;
            double t_r = sum_real + y_corr_r;
            corr_real = (t_r - sum_real) - y_corr_r;
            sum_real = t_r;

            /* Kahan summation for imaginary part */
            double y_corr_i = prod_imag - corr_imag;
            double t_i = sum_imag + y_corr_i;
            corr_imag = (t_i - sum_imag) - y_corr_i;
            sum_imag = t_i;
        }
    } else {
        /* General stride */
        int ix = (incx > 0) ? 0 : (n - 1) * (-incx);
        int iy = (incy > 0) ? 0 : (n - 1) * (-incy);

        for (int i = 0; i < n; i++) {
            /* Conjugate multiply: conj(x[ix]) * y[iy] */
            double xr = __real__(x[ix]);
            double xi = __imag__(x[ix]);
            double yr = __real__(y[iy]);
            double yi = __imag__(y[iy]);

            /* Conjugate formula: (xr - i*xi) * (yr + i*yi) */
            double prod_real = xr * yr + xi * yi; /* Note: ADDITION */
            double prod_imag = xr * yi - xi * yr; /* Note: SUBTRACTION */

            /* Kahan summation for real part */
            double y_corr_r = prod_real - corr_real;
            double t_r = sum_real + y_corr_r;
            corr_real = (t_r - sum_real) - y_corr_r;
            sum_real = t_r;

            /* Kahan summation for imaginary part */
            double y_corr_i = prod_imag - corr_imag;
            double t_i = sum_imag + y_corr_i;
            corr_imag = (t_i - sum_imag) - y_corr_i;
            sum_imag = t_i;

            ix += incx;
            iy += incy;
        }
    }

    /* Build complex result: sum_real + i*sum_imag */
    double _Complex result = (double _Complex){sum_real, sum_imag};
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
FBR_EXPORT double _Complex zdotc_(const int *n_ptr, const double _Complex *x, const int *incx_ptr, const double _Complex *y,
                       const int *incy_ptr) {
    return zdotc_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

/* Backward compatibility alias */
double _Complex zdotc(const int *n_ptr, const double _Complex *x, const int *incx_ptr, const double _Complex *y,
                      const int *incy_ptr) {
    return zdotc_(n_ptr, x, incx_ptr, y, incy_ptr);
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
void cblas_zdotc(double _Complex *result, int n, const double _Complex *x, int incx, const double _Complex *y, int incy) {
    *result = zdotc_ref(n, x, incx, y, incy);
}

