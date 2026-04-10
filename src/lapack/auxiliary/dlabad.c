/**
 * @file dlabad.c
 * @brief DLABAD - Adjust machine constants on machines with large exponent range
 */

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT void dlabad_(double *small, double *large) {
    if (log10(*large) > 2.0e3) {
        *small = sqrt(*small);
        *large = sqrt(*large);
    }
}
