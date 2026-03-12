#include "../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void slassq_(int *n, float *x, int *incx, float *scale, float *sumsq) {
    int nn = *n, inc = *incx;
    if (nn <= 0 || inc <= 0)
        return;

    float scl = *scale, ssq = *sumsq;
    int ix = 0;
    for (int i = 0; i < nn; i++) {
        float absval = fabsf(x[ix]);
        if (absval > 0.0f) {
            if (scl < absval) {
                ssq = 1.0f + ssq * (scl / absval) * (scl / absval);
                scl = absval;
            } else {
                ssq += (absval / scl) * (absval / scl);
            }
        }
        ix += inc;
    }
    *scale = scl;
    *sumsq = ssq;
}

/* slassq: no-underscore C alias for Fortran-convention slassq_ */
FBR_EXPORT void slassq(int *n, float *x, int *incx, float *scale, float *sumsq) {
    slassq_(n, x, incx, scale, sumsq);
}
