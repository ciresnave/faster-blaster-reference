/**
 * @file dasum.c
 * @brief Reference implementation of DASUM (Double precision absolute value sum)
 *
 * DASUM: result = sum(|x_i|)
 */

#include <blas_reference.h>

/**
 * Double precision sum of absolute values
 */
BLAS_L1_KERNEL
double dasum_ref(int n, const double *x, int incx) {
    if (n <= 0)
        return 0.0;
    if (incx <= 0)
        return 0.0;

    double sum = 0.0;
    int ix = 0;

    for (int i = 0; i < n; i++) {
        sum += fabs(x[ix]);
        ix += incx;
    }

    return sum;
}

FBR_EXPORT double dasum_(const int *n_ptr, const double *x, const int *incx_ptr) {
    return dasum_ref(*n_ptr, x, *incx_ptr);
}

FBR_EXPORT double cblas_dasum(int n, const double *x, int incx) {
    return dasum_ref(n, x, incx);
}

