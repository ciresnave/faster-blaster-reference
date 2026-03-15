/* dzsum1 - Sum absolute values (stub) */
#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dzsum1_(int *n, double _Complex *cx, int *incx) {
    int nn = n ? *n : 0;
    int inc = incx ? *incx : 1;
    double sum = 0.0;
    for (int i = 0; i < nn; i++) {
        double re = __real__(cx[i * inc]);
        double im = __imag__(cx[i * inc]);
        sum += fabs(re) + fabs(im);
    }
    return sum;
}

