/* scsum1 - Sum absolute values complex (stub) */
#include <blas_reference.h>
#include <math.h>

LAPACK_AUX double scsum1_(int *n, float _Complex *cx, int *incx) {
    int nn = n ? *n : 0;
    int inc = incx ? *incx : 1;
    double sum = 0.0;
    for (int i = 0; i < nn; i++) {
        float re = __real__(cx[i * inc]);
        float im = __imag__(cx[i * inc]);
        sum += fabsf(re) + fabsf(im);
    }
    return sum;
}
