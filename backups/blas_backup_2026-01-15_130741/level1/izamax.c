/**
#include "blas_complex.h"
 * @file izamax.c
 * @brief Reference implementation of IZAMAX (Complex double precision index of maximum absolute value)
 *
 * IZAMAX: result = index i where |x_i| is maximum (absolute value of complex number)
 *
 * Returns 1-based index for BLAS compatibility.
 */
#include <blas_reference.h>
#include <math.h>

/**
 * Complex double precision index of maximum absolute value (1-based indexing)
 */
int izamax_ref(int n, const double_complex *x, int incx) {
    if (n <= 0) return 0;
    if (incx <= 0) return 0;
    
    int max_idx = 1;
    double max_val = sqrt(__real__(x[0]) * __real__(x[0]) + __imag__(x[0]) * __imag__(x[0]));
    
    int ix = incx;
    for (int i = 2; i <= n; i++) {
        double absval = sqrt(__real__(x[ix]) * __real__(x[ix]) + __imag__(x[ix]) * __imag__(x[ix]));
        if (absval > max_val) {
            max_val = absval;
            max_idx = i;
        }
        ix += incx;
    }
    
    return max_idx;
}

