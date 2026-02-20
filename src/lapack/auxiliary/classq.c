/* classq - Update sum of squares (stub) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX void classq_(int *n, float _Complex *x, int *incx, float *scale, float *sumsq) {
    (void)n; (void)x; (void)incx;
    if (scale) *scale = 1.0f;
    if (sumsq) *sumsq = 0.0f;
}
