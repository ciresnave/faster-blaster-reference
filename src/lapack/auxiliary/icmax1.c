/* icmax1 - Index of max complex value (stub) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX int icmax1_(int *n, float _Complex *cx, int *incx) {
    int nn = n ? *n : 0;
    int inc = incx ? *incx : 1;
    int maxidx = 1;
    float maxval = 0.0f;
    for (int i = 0; i < nn; i++) {
        float re = __real__(cx[i * inc]);
        float im = __imag__(cx[i * inc]);
        float val = fabsf(re) + fabsf(im);
        if (val > maxval) {
            maxval = val;
            maxidx = i + 1;
        }
    }
    return maxidx;
}
