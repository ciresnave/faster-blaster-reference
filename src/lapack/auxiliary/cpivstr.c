#include <blas_reference.h>

/*
 * CPIVSTR - Process/compress a pivot array (reference stub).
 * Sets info=0.
 */
LAPACK_KERNEL FBR_EXPORT void cpivstr_(int *n, int *ipiv, int *info) {
    *info = 0;
    (void)n;
    (void)ipiv;
}
