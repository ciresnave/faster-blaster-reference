#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

static void slassq_update(float absval, float *scale, float *sumsq) {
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

LAPACK_AUX FBR_EXPORT void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq) {
    int nn = *n;
    int inc = *incx;

    if (nn <= 0) {
        return;
    }

    int ix = (inc < 0) ? ((1 - nn) * inc) : 0;
    int stop = ix + (nn * inc);

    for (; ix != stop; ix += inc) {
        slassq_update(fabsf(x[ix]), scale, sumsq);
    }
}
