#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>

static void zlassq_update(double absval, double *scale, double *sumsq) {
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

LAPACK_AUX FBR_EXPORT void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq) {
    int nn = *n;
    int inc = *incx;

    if (nn <= 0) {
        return;
    }

    int ix = (inc < 0) ? ((1 - nn) * inc) : 0;
    int stop = ix + (nn * inc);

    for (; ix != stop; ix += inc) {
        zlassq_update(fabs(creal(x[ix])), scale, sumsq);
        zlassq_update(fabs(cimag(x[ix])), scale, sumsq);
    }
}
