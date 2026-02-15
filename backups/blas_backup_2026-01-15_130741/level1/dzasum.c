/**
#include "blas_complex.h"
 * @file dzasum.c
 * @brief Reference implementation of DZASUM (Complex double precision absolute value sum)
 *
 * DZASUM: result = sum(|real(x_i)| + |imag(x_i)|)
 */
#include <blas_reference.h>
#include <math.h>

/**
 * Complex double precision sum of absolute values
 */
BLAS_L1_KERNEL
double dzasum_ref(int n, const double_complex *x, int incx) {
    if (n <= 0) return 0.0;
    if (incx <= 0) return 0.0;
    
    double sum = 0.0;
    int ix = 0;
    
    for (int i = 0; i < n; i++) {
        sum += fabs(__real__(x[ix])) + fabs(__imag__(x[ix]));
        ix += incx;
    }
    
    return sum;
}

