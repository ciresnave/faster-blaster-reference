#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>

/* dznrm2 - Euclidean norm of complex double vector, returns real */
BLAS_L1_KERNEL
double dznrm2_(int *n, double_complex *x, int *incx) {
    int i, ix;
    double scale = 0.0, ssq = 1.0, temp, absxi;
    if (*n <= 0 || *incx <= 0)
        return 0.0;
    ix = 0;
    for (i = 0; i < *n; i++) {
        if (__real__(x[ix]) != 0.0) {
            absxi = fabs(__real__(x[ix]));
            if (scale < absxi) {
                temp = scale / absxi;
                ssq = 1.0 + ssq * temp * temp;
                scale = absxi;
            } else {
                temp = absxi / scale;
                ssq += temp * temp;
            }
        }
        if (__imag__(x[ix]) != 0.0) {
            absxi = fabs(__imag__(x[ix]));
            if (scale < absxi) {
                temp = scale / absxi;
                ssq = 1.0 + ssq * temp * temp;
                scale = absxi;
            } else {
                temp = absxi / scale;
                ssq += temp * temp;
            }
        }
        ix += *incx;
    }
    return scale * sqrt(ssq);
}
