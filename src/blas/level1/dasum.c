/**
 * @file dasum.c
 * @brief Reference implementation of DASUM (Double precision absolute value sum)
 *
 * DASUM: result = sum(|x_i|)
 */

#include <blas_reference.h>

FBR_EXPORT double cblas_dasum(int n, const double *x, int incx);

/**
 * Double precision sum of absolute values
 */

FBR_EXPORT double dasum_(const int *n_ptr, const double *x, const int *incx_ptr) {
    return cblas_dasum(*n_ptr, x, *incx_ptr);
}

FBR_EXPORT double cblas_dasum(int n, const double *x, int incx) {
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

