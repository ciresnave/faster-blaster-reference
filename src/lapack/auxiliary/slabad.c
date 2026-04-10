/**
 * @file slabad.c
 * @brief SLABAD - Adjust machine constants on machines with large exponent range
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void slabad_(float *small, float *large) {
    if (log10f(*large) > 2.0e3F) {
        *small = sqrtf(*small);
        *large = sqrtf(*large);
    }
}
