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

FBR_EXPORT float cblas_cnrm2(int n, const float_complex *x, int incx);

/**
 * Complex single precision Euclidean norm
 */
/**
 * Fortran-style wrapper for CNRM2
 */
FBR_EXPORT float cnrm2_(const int *n_ptr, const float_complex *x, const int *incx_ptr) {
    return cblas_cnrm2(*n_ptr, x, *incx_ptr);
}

/**
 * CBLAS-style wrapper for CNRM2
 */
FBR_EXPORT float cblas_cnrm2(int n, const float_complex *x, int incx) {
    if (n <= 0 || incx <= 0) {
        return 0.0F;
    }

    float scale = 0.0F;
    float ssq = 1.0F;
    int ix = 0;

    for (int i = 0; i < n; i++) {
        float absreal = fabsf(__real__(x[ix]));
        if (absreal > 0.0F) {
            if (scale < absreal) {
                float ratio = scale / absreal;
                ssq = 1.0F + (ssq * ratio * ratio);
                scale = absreal;
            } else {
                float ratio = absreal / scale;
                ssq += ratio * ratio;
            }
        }

        float absimag = fabsf(__imag__(x[ix]));
        if (absimag > 0.0F) {
            if (scale < absimag) {
                float ratio = scale / absimag;
                ssq = 1.0F + (ssq * ratio * ratio);
                scale = absimag;
            } else {
                float ratio = absimag / scale;
                ssq += ratio * ratio;
            }
        }

        ix += incx;
    }

    return scale * sqrtf(ssq);
}
