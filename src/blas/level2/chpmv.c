/**
#include "blas_complex.h"
 * @file chpmv.c
 * @brief Reference implementation of CHPMV (Complex single Hermitian packed MV)
 *
 * CHPMV: y := alpha*A*x + beta*y where A is Hermitian packed
 */
#include <complex.h>
#include <blas_reference.h>

static inline float_complex conj_f(float_complex a) { return (float_complex){__real__(a), -__imag__(a)}; }
static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a)*__real__(b) - __imag__(a)*__imag__(b), __real__(a)*__imag__(b) + __imag__(a)*__real__(b)};
}
static inline float_complex cadd_f(float_complex a, float_complex b) { return (float_complex){__real__(a)+__real__(b), __imag__(a)+__imag__(b)}; }
void chpmv_ref(char uplo, int n, float_complex alpha, const float_complex *AP, const float_complex *x, int incx,
               float_complex beta, float_complex *y, int incy) {
    if (n <= 0) return;
    int iy = 0;
    if (__real__(beta) == 0.0f && __imag__(beta) == 0.0f) {
        for (int i = 0; i < n; i++) { __real__(y[iy]) = __imag__(y[iy]) = 0.0f; iy += incy; }
    } else if (__real__(beta) != 1.0f || __imag__(beta) != 0.0f) {
        iy = 0;
        for (int i = 0; i < n; i++) { y[iy] = cmul_f(beta, y[iy]); iy += incy; }
    }
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int kk = 0, ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float _Complex sum; __real__(sum) = 0.0f; __imag__(sum) = 0.0f;
            int jx = 0;
            for (int j = 0; j < i; j++) { sum = cadd_f(sum, cmul_f(AP[kk + j], x[jx])); jx += incx; }
            sum = cadd_f(sum, cmul_f((float_complex){__real__(AP[kk + i]), 0.0f}, x[jx]));
            jx += incx;
            for (int j = i + 1; j < n; j++) { sum = cadd_f(sum, cmul_f(conj_f(AP[kk + j]), x[jx])); jx += incx; }
            y[iy] = cadd_f(y[iy], cmul_f(alpha, sum));
            kk += i + 1;
            iy += incy;
        }
    } else {
        int kk = 0, ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float _Complex sum; __real__(sum) = 0.0f; __imag__(sum) = 0.0f;
            int jx = 0;
            for (int j = 0; j <= i; j++) { sum = cadd_f(sum, cmul_f(AP[kk], x[jx])); kk++; jx += incx; }
            for (int j = i + 1; j < n; j++) { sum = cadd_f(sum, cmul_f(conj_f(AP[kk]), x[jx])); kk++; jx += incx; }
            y[iy] = cadd_f(y[iy], cmul_f(alpha, sum));
            iy += incy;
        }
    }
}


