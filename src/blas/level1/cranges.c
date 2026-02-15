/* cranges - Complex single precision range statistics (min, max, range by magnitude) */
#include <math.h>
#include <complex.h>
#include <float.h>

/*
 * NOTE: Complex magnitude computation
 * We use __builtin_cabsf() instead of cabsf() from libm.
 * This is essential on Windows: the Windows SDK defines cabsf() to accept
 * _Fcomplex (a struct type), not C23's native _Complex float type.
 * Clang's __builtin_cabsf() works directly with native _Complex float values,
 * ensuring C23 compliance across all platforms without SDK interference.
 */

static inline void cranges_ref(int n, const float _Complex *x, int incx, float *minval, float *maxval, float *range) {
    if (n <= 0) {
        *minval = FLT_MAX;
        *maxval = -FLT_MAX;
        *range = 0.0F;
        return;
    }

    float val0 = __builtin_cabsf(x[0]);
    *minval = val0;
    *maxval = val0;
    
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            float val = __builtin_cabsf(x[i]);
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            float val = __builtin_cabsf(x[ix]);
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
            ix += incx;
        }
    }
    
    *range = *maxval - *minval;
}

void cranges_(const int *n_ptr, const float _Complex *x, const int *incx_ptr, float *minval, float *maxval, float *range) {
    cranges_ref(*n_ptr, x, *incx_ptr, minval, maxval, range);
}

void cblas_cranges(int n, const float _Complex *x, int incx, float *minval, float *maxval, float *range) {
    cranges_ref(n, x, incx, minval, maxval, range);
}
