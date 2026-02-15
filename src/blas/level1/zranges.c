/* zranges - Complex double precision range statistics (min, max, range by magnitude) */
#include <math.h>
#include <complex.h>
#include <float.h>

static inline double compute_magnitude_d(double _Complex z) {
    /* Extract real and imaginary parts without creal/cimag to avoid Windows SDK issues */
    double *parts = (double*)&z;
    double real = parts[0];
    double imag = parts[1];
    return sqrt(real*real + imag*imag);
}

static inline void zranges_ref(int n, const double _Complex *x, int incx, double *minval, double *maxval, double *range) {
    if (n <= 0) {
        *minval = DBL_MAX;
        *maxval = -DBL_MAX;
        *range = 0.0;
        return;
    }
    
    double val0 = compute_magnitude_d(x[0]);
    *minval = val0;
    *maxval = val0;
    
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            double val = compute_magnitude_d(x[i]);
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            double val = compute_magnitude_d(x[ix]);
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
            ix += incx;
        }
    }
    
    *range = *maxval - *minval;
}

void zranges_(const int *n_ptr, const double _Complex *x, const int *incx_ptr, double *minval, double *maxval, double *range) {
    zranges_ref(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void cblas_zranges(int n, const double _Complex *x, int incx, double *minval, double *maxval, double *range) {
    zranges_ref(n, x, incx, minval, maxval, range);
}
