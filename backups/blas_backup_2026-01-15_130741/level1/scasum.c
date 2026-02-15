/**
#include "blas_complex.h"
 * @file scasum.c
 * @brief Reference implementation of SCASUM (Complex single precision absolute value sum)
 *
 * SCASUM: result = sum(|real(x_i)| + |imag(x_i)|)
 */
#include <blas_reference.h>
#include <math.h>

/**
 * Complex single precision sum of absolute values
 */
BLAS_L1_KERNEL
float scasum_ref(int n, const float_complex *x, int incx) {
    if (n <= 0) return 0.0f;
    if (incx <= 0) return 0.0f;
    
    float sum = 0.0f;
    int ix = 0;
    
    for (int i = 0; i < n; i++) {
        sum += fabsf(__real__(x[ix])) + fabsf(__imag__(x[ix]));
        ix += incx;
    }
    
    return sum;
}

