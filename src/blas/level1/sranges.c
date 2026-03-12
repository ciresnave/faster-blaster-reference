#include <blas_reference.h>
/* sranges - Single precision range statistics (min, max, range) */
static inline void sranges_ref(int n, const float *x, int incx, float *minval, float *maxval, float *range) {
    if (n <= 0) {
        *minval = FLT_MAX;
        *maxval = -FLT_MAX;
        *range = 0.0F;
        return;
    }
    
    *minval = x[0];
    *maxval = x[0];
    
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            float val = x[i];
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            float val = x[ix];
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
            ix += incx;
        }
    }
    
    *range = *maxval - *minval;
}

FBR_EXPORT void cblas_sranges(int n, const float *x, int incx, float *minval, float *maxval, float *range) {
    sranges_ref(n, x, incx, minval, maxval, range);
}

FBR_EXPORT void sranges_(const int *n, const float *x, const int *incx, float *minval, float *maxval, float *range_val) {
    sranges_ref(*n, x, *incx, minval, maxval, range_val);
}
