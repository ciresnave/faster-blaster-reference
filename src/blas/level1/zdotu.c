/**
 * @file zdotu.c
 * @brief Reference implementation of ZDOTU (Complex double precision DOT Unconjugated)
 *
 * ZDOTU: x^T * y (complex double precision)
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
 * Complex double precision unconjugated dot product with Kahan summation
 *
 * Computes: result = sum_{i=0}^{n-1} x[i*incx] * y[i*incy]
 * Uses separate Kahan compensation for real and imaginary parts for high accuracy.
 *
 * Complex multiplication: (xr + i*xi) * (yr + i*yi) = (xr*yr - xi*yi) + i*(xr*yi + xi*yr)
 *
 * @param n Number of elements
 * @param x Input vector x (complex double)
 * @param incx Stride for x (can be negative)
 * @param y Input vector y (complex double)
 * @param incy Stride for y (can be negative)
 * @return Dot product of x and y (no conjugation)
 */
BLAS_L1_KERNEL
double _Complex zdotu_ref(int n, const double _Complex *x, int incx, const double _Complex *y, int incy) {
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
            /* Complex multiply: x[i] * y[i] */
            double xr = __real__(x[i]);
            double xi = __imag__(x[i]);
            double yr = __real__(y[i]);
            double yi = __imag__(y[i]);

            double prod_real = xr * yr - xi * yi;
            double prod_imag = xr * yi + xi * yr;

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
            /* Complex multiply: x[ix] * y[iy] */
            double xr = __real__(x[ix]);
            double xi = __imag__(x[ix]);
            double yr = __real__(y[iy]);
            double yi = __imag__(y[iy]);

            double prod_real = xr * yr - xi * yi;
            double prod_imag = xr * yi + xi * yr;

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
FBR_EXPORT double _Complex zdotu_(const int *n_ptr, const double _Complex *x, const int *incx_ptr, const double _Complex *y,
                       const int *incy_ptr) {
    return zdotu_ref(*n_ptr, x, *incx_ptr, y, *incy_ptr);
}

/* Backward compatibility alias */
double _Complex zdotu(const int *n_ptr, const double _Complex *x, const int *incx_ptr, const double _Complex *y,
                      const int *incy_ptr) {
    return zdotu_(n_ptr, x, incx_ptr, y, incy_ptr);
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
void cblas_zdotu(double _Complex *result, int n, const double _Complex *x, int incx, const double _Complex *y, int incy) {
    *result = zdotu_ref(n, x, incx, y, incy);
}

