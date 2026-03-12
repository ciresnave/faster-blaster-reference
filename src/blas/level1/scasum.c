/**
 * @file scasum.c
 * @brief Reference implementation of SCASUM (Complex single precision absolute value sum)
 *
 * SCASUM: result = sum(|real(x_i)| + |imag(x_i)|) for complex single input
 */
#include <blas_reference.h>

/**
 * Complex single precision sum of absolute values
 */
BLAS_L1_KERNEL
float scasum_ref(int n, const float _Complex *x, int incx) {
    if (n <= 0)
        return 0.0f;
    if (incx <= 0)
        return 0.0f;

    float sum = 0.0f;
    int ix = 0;

    for (int i = 0; i < n; i++) {
        sum += fabsf(crealf(x[ix])) + fabsf(cimagf(x[ix]));
        ix += incx;
    }

    return sum;
}

FBR_EXPORT float scasum_(const int *n_ptr, const float _Complex *x, const int *incx_ptr) {
    return scasum_ref(*n_ptr, x, *incx_ptr);
}

FBR_EXPORT float cblas_scasum(int n, const float _Complex *x, int incx) {
    return scasum_ref(n, x, incx);
}

