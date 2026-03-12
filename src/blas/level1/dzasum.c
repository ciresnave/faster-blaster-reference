/**
 * @file dzasum.c
 * @brief Reference implementation of DZASUM (Complex double precision absolute value sum)
 *
 * DZASUM: result = sum(|real(x_i)| + |imag(x_i)|) for complex double input
 */
#include <blas_reference.h>

/**
 * Complex double precision sum of absolute values
 */
BLAS_L1_KERNEL
double dzasum_ref(int n, const double _Complex *x, int incx) {
    if (n <= 0)
        return 0.0;
    if (incx <= 0)
        return 0.0;

    double sum = 0.0;
    int ix = 0;

    for (int i = 0; i < n; i++) {
        sum += fabs(creal(x[ix])) + fabs(cimag(x[ix]));
        ix += incx;
    }

    return sum;
}

FBR_EXPORT double dzasum_(const int *n_ptr, const double _Complex *x, const int *incx_ptr) {
    return dzasum_ref(*n_ptr, x, *incx_ptr);
}

FBR_EXPORT double cblas_dzasum(int n, const double _Complex *x, int incx) {
    return dzasum_ref(n, x, incx);
}

