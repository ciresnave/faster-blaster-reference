/**
 * @file classq.c
 * @brief CLASSQ - Update a sum of squares in scaled form
 *
 * Computes the values scale and sumsq such that:
 *   scale_out^2 * sumsq_out = scale_in^2 * sumsq_in + sum(|x[i]|^2)
 *
 * Uses a numerically stable scaled representation to avoid overflow/underflow.
 * For each complex element x[i], |x[i]| = cabsf(x[i]).
 */
#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX FBR_EXPORT void classq_(int *n, float _Complex *x, int *incx, float *scale,
                        float *sumsq) {
    int nn = *n, ix = 0, inc = *incx;

    if (nn <= 0) return;

    if (*scale == 0.0f) {
        *scale = 0.0f;
        *sumsq = 1.0f;
    }

    if (inc < 0) ix = (1 - nn) * inc;

    for (int i = 0; i < nn; i++, ix += inc) {
        float absval = cabsf(x[ix]);
        if (absval > 0.0f) {
            if (*scale < absval) {
                float ratio = *scale / absval;
                *sumsq = 1.0f + *sumsq * ratio * ratio;
                *scale = absval;
            } else {
                float ratio = absval / *scale;
                *sumsq += ratio * ratio;
            }
        }
    }
}

