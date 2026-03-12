#include <blas_reference.h>
/* dranges - Double precision range statistics (min, max, range) */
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

FBR_EXPORT void cblas_dranges(int n, const double *x, int incx, double *minval, double *maxval, double *range) {
    dranges_ref(n, x, incx, minval, maxval, range);
}

FBR_EXPORT void dranges_(const int *n, const double *x, const int *incx, double *minval, double *maxval, double *range_val) {
    dranges_ref(*n, x, *incx, minval, maxval, range_val);
}
