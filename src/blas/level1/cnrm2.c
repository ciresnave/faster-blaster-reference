/**
#include "blas_complex.h"
 * @file cnrm2.c
 * @brief Reference implementation of CNRM2 (Complex single precision Euclidean norm)
 *
 * CNRM2: result = sqrt(real(x^H * x)) = ||x||_2 for complex
 *
 * Uses scaled accumulation.
 */
#include <blas_reference.h>

/**
 * Complex single precision Euclidean norm
 */
BLAS_L1_KERNEL
float cnrm2_ref(int n, const float_complex *x, int incx) {
    if (n <= 0) return 0.0f;
    if (incx <= 0) return 0.0f;
    
    float scale = 0.0f;
    float ssq = 0.0f;
    
    int ix = 0;
    for (int i = 0; i < n; i++) {
        float absreal = fabsf(__real__(x[ix]));
        float absimag = fabsf(__imag__(x[ix]));
        
        if (absreal > 0.0f || absimag > 0.0f) {
            float absval = sqrtf(absreal * absreal + absimag * absimag);
            
            if (scale < absval) {
                float ratio = scale / absval;
                ssq = 1.0f + ssq * ratio * ratio;
                scale = absval;
            } else {
                float ratio = absval / scale;
                ssq += ratio * ratio;
            }
        }
        
        ix += incx;
    }
    
    return scale * sqrtf(ssq);
}
/**
 * Fortran-style wrapper for CNRM2
 */
FBR_EXPORT float cnrm2_(const int *n_ptr, const float_complex *x, const int *incx_ptr) {
    return cnrm2_ref(*n_ptr, x, *incx_ptr);
}

/**
 * CBLAS-style wrapper for CNRM2
 */
FBR_EXPORT float cblas_cnrm2(int n, const float_complex *x, int incx) {
    return cnrm2_ref(n, x, incx);
}