/**
#include "blas_complex.h"
 * @file zspr.c
 * @brief Reference implementation of ZSPR (Complex double precision Symmetric packed rank-1)
 *
 * ZSPR: AP := AP + alpha*x*y^T (Symmetric rank-1 update, packed storage)
 */
#include <blas_reference.h>

static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
/**
 * Complex double precision Symmetric rank-1 update (packed storage)
 */
void zspr_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx, double_complex *AP) {
    int x_start;

    if (n <= 0) {
        return;
    }
    if (incx == 0) {
        return;
    }
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle packed */
        int kk = 0;
        int ix = x_start;
        for (int i = 0; i < n; i++) {
            double_complex xi = x[ix];
            int jx = x_start;
            for (int j = 0; j <= i; j++) {
                double_complex prod = cmul_d(alpha, cmul_d(xi, x[jx]));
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
            double_complex xi = x[ix];
            int jx = ix;
            for (int j = i; j < n; j++) {
                double_complex prod = cmul_d(alpha, cmul_d(xi, x[jx]));
                __real__(AP[kk]) += __real__(prod);
                __imag__(AP[kk]) += __imag__(prod);
                kk++;
                jx += incx;
            }
            ix += incx;
        }
    }
}


