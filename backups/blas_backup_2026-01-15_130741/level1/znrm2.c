/**
#include "blas_complex.h"
 * @file znrm2.c
 * @brief Reference implementation of ZNRM2 (Complex double precision Euclidean norm)
 *
 * ZNRM2: result = sqrt(real(x^H * x)) = ||x||_2 for complex double
 *
 * Uses scaled accumulation.
 */
#include <blas_reference.h>
#include <math.h>

/**
 * Complex double precision Euclidean norm
 */
BLAS_L1_KERNEL
double znrm2_ref(int n, const double_complex *x, int incx) {
    if (n <= 0) return 0.0;
    if (incx <= 0) return 0.0;
    
    double scale = 0.0;
    double ssq = 0.0;
    
    int ix = 0;
    for (int i = 0; i < n; i++) {
        double absreal = fabs(__real__(x[ix]));
        double absimag = fabs(__imag__(x[ix]));
        
        if (absreal > 0.0 || absimag > 0.0) {
            double absval = sqrt(absreal * absreal + absimag * absimag);
            
            if (scale < absval) {
                double ratio = scale / absval;
                ssq = 1.0 + ssq * ratio * ratio;
                scale = absval;
            } else {
                double ratio = absval / scale;
                ssq += ratio * ratio;
            }
        }
        
        ix += incx;
    }
    
    return scale * sqrt(ssq);
}
