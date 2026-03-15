#include "../../../include/complex_math_builtins.h"
#include <blas_reference.h>
LAPACK_AUX FBR_EXPORT void zlassq_(int *n, double _Complex *x, int *incx, double *scale, double *sumsq) {
    int nn = *n, inc = *incx;
    if (nn <= 0 || inc <= 0)
        return;

    double scl = *scale, ssq = *sumsq;
    int ix = 0;
    for (int i = 0; i < nn; i++) {
        double absval = cabs(x[ix]);
        if (absval > 0.0) {
            if (scl < absval) {
                ssq = 1.0 + ssq * (scl / absval) * (scl / absval);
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

/* zlassq: no-underscore C alias for Fortran-convention zlassq_ */
FBR_EXPORT void zlassq(int *n, double _Complex *x, int *incx, double *scale, double *sumsq) {
    zlassq_(n, x, incx, scale, sumsq);
}
