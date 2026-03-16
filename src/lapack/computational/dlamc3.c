#include <blas_reference.h>
#include <math.h>

/*
 * DLAMC3 - Helper for computing machine epsilon.
 * Returns a + b to prevent compiler optimization from eliminating
 * the addition used in floating-point precision calculations.
 * This is the standard LAPACK machine constant helper.
 */
LAPACK_KERNEL FBR_EXPORT double dlamc3_(double *a, double *b) {
    volatile double result = *a + *b;
    return result;
}
