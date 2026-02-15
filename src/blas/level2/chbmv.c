/**
#include "blas_complex.h"
 * @file chbmv.c
 * @brief Reference implementation of CHBMV (Complex single precision Hermitian banded matrix-vector)
 *
 * CHBMV: y := alpha*A*x + beta*y where A is Hermitian banded
 */
#include <complex.h>
#include <blas_reference.h>
#include <math.h>

static inline float_complex conj_f(float_complex a) {
    return (float_complex){__real__(a), -__imag__(a)};
}
static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
static inline float_complex cadd_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
/**
 * Complex single precision Hermitian banded matrix-vector
 */
void chbmv_ref(char uplo, int n, int k, float_complex alpha, const float_complex *A, int lda,
               const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    
    if (n <= 0) return;
    
    // Scale y by beta
    if (__real__(beta) == 0.0f && __imag__(beta) == 0.0f) {
        int iy = 0;
        for (int i = 0; i < n; i++) { __real__(y[iy]) = 0.0f; __imag__(y[iy]) = 0.0f; iy += incy; }
    } else if (__real__(beta) != 1.0f || __imag__(beta) != 0.0f) {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            float_complex prod = cmul_f(beta, y[iy]);
            y[iy] = prod;
            iy += incy;
        }
    }
    
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            float _Complex sum; __real__(sum) = 0.0f; __imag__(sum) = 0.0f;
            int jstart = (i - k > 0) ? (i - k) : 0;
            int ix = jstart * incx;
            for (int j = jstart; j <= i; j++) {
                if (j < i) {
                    sum = cadd_f(sum, cmul_f(A[k + i - j + j * lda], x[ix]));
                } else {
                    sum = cadd_f(sum, cmul_f((float_complex){__real__(A[k + i * lda]), 0.0f}, x[ix]));
                }
                ix += incx;
            }
            int jx = (i + 1) * incx;
            for (int j = i + 1; j < fminf(i + k + 1, n); j++) {
                sum = cadd_f(sum, cmul_f(conj_f(A[j - i - 1 + i * lda]), x[jx]));
                jx += incx;
            }
            y[iy] = cadd_f(y[iy], cmul_f(alpha, sum));
            iy += incy;
        }
    } else {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            float _Complex sum; __real__(sum) = 0.0f; __imag__(sum) = 0.0f;
            int ix = fmaxf(0, i - k) * incx;
            for (int j = fmaxf(0, i - k); j < i; j++) {
                sum = cadd_f(sum, cmul_f(conj_f(A[i - j - 1 + j * lda]), x[ix]));
                ix += incx;
            }
            sum = cadd_f(sum, cmul_f((float_complex){__real__(A[i * lda]), 0.0f}, x[ix]));
            ix += incx;
            for (int j = i + 1; j <= fminf(i + k, n - 1); j++) {
                sum = cadd_f(sum, cmul_f(A[j - i + i * lda], x[ix]));
                ix += incx;
            }
            y[iy] = cadd_f(y[iy], cmul_f(alpha, sum));
            iy += incy;
        }
    }
}


