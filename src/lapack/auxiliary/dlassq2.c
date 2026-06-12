#include "../include/complex_math_builtins.h"
#include <blas_reference.h>

static void dlassq2_update(double absval, double *scale, double *sumsq) {
    if (absval > 0.0 || isnan(absval)) {
        if (*scale < absval) {
            double ratio = *scale / absval;
            *sumsq = (*sumsq * ratio * ratio) + 1.0;
            *scale = absval;
        } else {
            double ratio = absval / *scale;
            *sumsq += ratio * ratio;
        }
    }
}

LAPACK_AUX FBR_EXPORT void dlassq2_(int *n, double *x, int *incx, double *scale, double *sumsq) {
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
        dlassq2_update(fabs(x[ix]), scale, sumsq);
    }
}