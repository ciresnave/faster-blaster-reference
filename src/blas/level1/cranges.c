/* cranges - Complex single precision range statistics (min, max, range by magnitude) */
#include <math.h>
#include <complex.h>
#include <float.h>

static inline float compute_magnitude_f(float _Complex z) {
    /* Extract real and imaginary parts without crealf/cimagf to avoid Windows SDK issues */
    float *parts = (float*)&z;
    float real = parts[0];
    float imag = parts[1];
    return sqrtf(real*real + imag*imag);
}

static inline void cranges_ref(int n, const float _Complex *x, int incx, float *minval, float *maxval, float *range) {
    if (n <= 0) {
        *minval = FLT_MAX;
        *maxval = -FLT_MAX;
        *range = 0.0F;
        return;
    }
    
    float val0 = compute_magnitude_f(x[0]);
    *minval = val0;
    *maxval = val0;
    
    if (incx == 1) {
        for (int i = 1; i < n; i++) {
            float val = compute_magnitude_f(x[i]);
            if (val < *minval) *minval = val;
            if (val > *maxval) *maxval = val;
        }
    } else {
        int ix = (incx > 0) ? incx : (1 - n) * incx;
        for (int i = 1; i < n; i++) {
            float val = compute_magnitude_f(x[ix]);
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
