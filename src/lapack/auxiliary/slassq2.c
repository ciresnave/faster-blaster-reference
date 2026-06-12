#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

static void slassq2_update(float absval, float *scale, float *sumsq) {
    if (absval > 0.0F || isnan(absval)) {
        if (*scale < absval) {
            float ratio = *scale / absval;
            *sumsq = (*sumsq * ratio * ratio) + 1.0F;
            *scale = absval;
        } else {
            float ratio = absval / *scale;
            *sumsq += ratio * ratio;
        }
    }
}

LAPACK_AUX FBR_EXPORT void slassq2_(int *n, float *x, int *incx, float *scale, float *sumsq) {
    int nn;
    int inc;
    int ix;
    int stop;

    if (n == NULL || x == NULL || incx == NULL || scale == NULL || sumsq == NULL) {
        return;
    }

    nn = *n;
    inc = *incx;

    if (nn <= 0) {
        return;
    }

    ix = (inc < 0) ? ((1 - nn) * inc) : 0;
    stop = ix + (nn * inc);

    for (; ix != stop; ix += inc) {
        slassq2_update(fabsf(x[ix]), scale, sumsq);
    }
}