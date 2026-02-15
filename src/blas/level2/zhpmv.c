/**
#include "blas_complex.h"
 * @file zhpmv.c
 * @brief Reference implementation of ZHPMV (Complex double Hermitian packed MV)
 *
 * ZHPMV: y := alpha*A*x + beta*y where A is Hermitian packed
 */
#include <complex.h>
#include <blas_reference.h>

static inline double_complex conj_d(double_complex a) { return (double_complex){__real__(a), -__imag__(a)}; }
static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){__real__(a)*__real__(b) - __imag__(a)*__imag__(b), __real__(a)*__imag__(b) + __imag__(a)*__real__(b)};
}
static inline double_complex cadd_d(double_complex a, double_complex b) { return (double_complex){__real__(a)+__real__(b), __imag__(a)+__imag__(b)}; }
void zhpmv_ref(char uplo, int n, double_complex alpha, const double_complex *AP, const double_complex *x, int incx,
               double_complex beta, double_complex *y, int incy) {
    if (n <= 0) return;
    int iy = 0;
    if (__real__(beta) == 0.0 && __imag__(beta) == 0.0) {
        for (int i = 0; i < n; i++) { __real__(y[iy]) = __imag__(y[iy]) = 0.0; iy += incy; }
    } else if (__real__(beta) != 1.0 || __imag__(beta) != 0.0) {
        iy = 0;
        for (int i = 0; i < n; i++) { y[iy] = cmul_d(beta, y[iy]); iy += incy; }
    }
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int kk = 0, ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            double _Complex sum; __real__(sum) = 0.0; __imag__(sum) = 0.0;
            int jx = 0;
            for (int j = 0; j < i; j++) { sum = cadd_d(sum, cmul_d(AP[kk + j], x[jx])); jx += incx; }
            sum = cadd_d(sum, cmul_d((double_complex){__real__(AP[kk + i]), 0.0}, x[jx]));
            jx += incx;
            for (int j = i + 1; j < n; j++) { sum = cadd_d(sum, cmul_d(conj_d(AP[kk + j]), x[jx])); jx += incx; }
            y[iy] = cadd_d(y[iy], cmul_d(alpha, sum));
            kk += i + 1;
            iy += incy;
        }
    } else {
        int kk = 0, ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            double _Complex sum; __real__(sum) = 0.0; __imag__(sum) = 0.0;
            int jx = 0;
            for (int j = 0; j <= i; j++) { sum = cadd_d(sum, cmul_d(AP[kk], x[jx])); kk++; jx += incx; }
            for (int j = i + 1; j < n; j++) { sum = cadd_d(sum, cmul_d(conj_d(AP[kk]), x[jx])); kk++; jx += incx; }
            y[iy] = cadd_d(y[iy], cmul_d(alpha, sum));
            iy += incy;
        }
    }
}


