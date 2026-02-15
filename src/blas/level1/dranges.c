/* dranges - Double precision range statistics (min, max, range) */
#include <math.h>
#include <float.h>

static inline void dranges_ref(int n, const double *x, int incx, double *minval, double *maxval, double *range) {
    if (n <= 0) {
        *minval = DBL_MAX;
        *maxval = -DBL_MAX;
        *range = 0.0;
        return;
    }
    
    *minval = x[0];
    *maxval = x[0];
    
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            double val = x[i];
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            double val = x[ix];
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
            ix += incx;
        }
    }
    
    *range = *maxval - *minval;
}

void dranges_(const int *n_ptr, const double *x, const int *incx_ptr, double *minval, double *maxval, double *range) {
    dranges_ref(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void cblas_dranges(int n, const double *x, int incx, double *minval, double *maxval, double *range) {
    dranges_ref(n, x, incx, minval, maxval, range);
}
