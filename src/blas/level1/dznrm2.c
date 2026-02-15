#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"
#include <complex.h>
#include <math.h>

/* dznrm2 - Euclidean norm of complex double vector */

BLAS_L1_KERNEL
static inline double dznrm2_ref(int n, const double_complex *x, int incx) {
    int i, ix;
    double scale = 0.0, ssq = 1.0, temp, absxi;
    if (n <= 0 || incx <= 0)
        return 0.0;
    ix = 0;
    for (i = 0; i < n; i++) {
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
        ix += incx;
    }
    return scale * sqrt(ssq);
}

/* Fortran wrapper: trailing underscore, pass-by-reference */
double dznrm2_(const int *n_ptr, const double_complex *x, const int *incx_ptr) {
    return dznrm2_ref(*n_ptr, x, *incx_ptr);
}

/* CBLAS wrapper: modern pass-by-value convention */
double cblas_dznrm2(int n, const double_complex *x, int incx) {
    return dznrm2_ref(n, x, incx);
}
