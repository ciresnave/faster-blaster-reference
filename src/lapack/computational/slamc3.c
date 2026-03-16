#include <blas_reference.h>

/* SLAMC3 - Force evaluation of a+b on the hardware. Used for machine epsilon calculation. */
LAPACK_KERNEL FBR_EXPORT float slamc3_(float *a, float *b) {
    volatile float result = *a + *b;
    return result;
}
