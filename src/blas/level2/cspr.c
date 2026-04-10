/**
#include "blas_complex.h"
 * @file cspr.c
 * @brief Reference implementation of CSPR (Complex single precision Symmetric packed rank-1)
 *
 * CSPR: AP := AP + alpha*x*y^T (Symmetric rank-1 update, packed storage)
 */
#include <blas_reference.h>

static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
/**
 * Complex single precision Symmetric rank-1 update (packed storage)
 */
void cspr_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx, float_complex *AP) {
    int x_start;

    if (n <= 0) {
        return;
    }
    if (incx == 0) {
        return;
    }
    if (__real__(alpha) == 0.0F && __imag__(alpha) == 0.0F) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle packed */
        int kk = 0;
        int ix = x_start;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            int jx = x_start;
            for (int j = 0; j <= i; j++) {
                float_complex prod = cmul_f(alpha, cmul_f(xi, x[jx]));
                __real__(AP[kk]) += __real__(prod);
                __imag__(AP[kk]) += __imag__(prod);
                kk++;
                jx += incx;
            }
            ix += incx;
        }
    } else {
        /* Lower triangle packed */
        int kk = 0;
        int ix = x_start;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            int jx = ix;
            for (int j = i; j < n; j++) {
                float_complex prod = cmul_f(alpha, cmul_f(xi, x[jx]));
                __real__(AP[kk]) += __real__(prod);
                __imag__(AP[kk]) += __imag__(prod);
                kk++;
                jx += incx;
            }
            ix += incx;
        }
    }
}


