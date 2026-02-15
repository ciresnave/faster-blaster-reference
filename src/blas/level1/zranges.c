/* zranges - Complex double precision range statistics (min, max, range by magnitude) */
#include <math.h>
#include <complex.h>
#include <float.h>

/*
 * NOTE: Complex magnitude computation
 * We use __builtin_cabs() instead of cabs() from libm.
 * This is essential on Windows: the Windows SDK defines cabs() to accept
 * _Dcomplex (a struct type), not C23's native _Complex double type.
 * Clang's __builtin_cabs() works directly with native _Complex double values,
 * ensuring C23 compliance across all platforms without SDK interference.
 */

static inline void zranges_ref(int n, const double _Complex *x, int incx, double *minval, double *maxval, double *range) {
    if (n <= 0) {
        *minval = DBL_MAX;
        *maxval = -DBL_MAX;
        *range = 0.0;
        return;
    }
    
    double val0 = __builtin_cabs(x[0]);
    *minval = val0;
    *maxval = val0;
    
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            double val = __builtin_cabs(x[i]);
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            double val = __builtin_cabs(x[ix]);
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
