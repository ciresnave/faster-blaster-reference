#include <blas_reference.h>

/**
 * @file zlacgv.c
 * @brief ZLACGV - LAPACK auxiliary operation
 */
FBR_EXPORT void zlacgv_(int *n, double _Complex *x, int *incx) {
    int nn = n ? *n : 0;
    int inc = incx ? *incx : 1;
    int offset = 0;

    if (nn <= 0 || x == NULL) {
        return;
    }

    if (inc == 1) {
        for (int i = 0; i < nn; i++) {
            double re = __real__(x[i]);
            double im = __imag__(x[i]);
            __real__(x[i]) = re;
            __imag__(x[i]) = -im;
        }
        return;
    }

    if (inc < 0) {
        offset = (1 - nn) * inc;
    }

    for (int i = 0; i < nn; i++) {
        double re = __real__(x[offset]);
        double im = __imag__(x[offset]);
        __real__(x[offset]) = re;
        __imag__(x[offset]) = -im;
        offset += inc;
    }
}

