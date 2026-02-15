/**
#include "blas_complex.h"
 * @file zhbmv.c
 * @brief Reference implementation of ZHBMV (Complex double precision Hermitian banded matrix-vector)
 *
 * ZHBMV: y := alpha*A*x + beta*y where A is Hermitian banded
 */
#include <complex.h>
#include <blas_reference.h>
#include <math.h>

static inline double_complex conj_d(double_complex a) {
    return (double_complex){__real__(a), -__imag__(a)};
}
static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
static inline double_complex cadd_d(double_complex a, double_complex b) {
    return (double_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
/**
 * Complex double precision Hermitian banded matrix-vector
 */
void zhbmv_ref(char uplo, int n, int k, double_complex alpha, const double_complex *A, int lda,
               const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    
    if (n <= 0) return;
    
    // Scale y by beta
    if (__real__(beta) == 0.0 && __imag__(beta) == 0.0) {
        int iy = 0;
        for (int i = 0; i < n; i++) { __real__(y[iy]) = 0.0; __imag__(y[iy]) = 0.0; iy += incy; }
    } else if (__real__(beta) != 1.0 || __imag__(beta) != 0.0) {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            double_complex prod = cmul_d(beta, y[iy]);
            y[iy] = prod;
            iy += incy;
        }
    }
    
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            double _Complex sum; __real__(sum) = 0.0; __imag__(sum) = 0.0;
            int jstart = (i - k > 0) ? (i - k) : 0;
            int ix = jstart * incx;
            for (int j = jstart; j <= i; j++) {
                if (j < i) {
                    sum = cadd_d(sum, cmul_d(A[k + i - j + j * lda], x[ix]));
                } else {
                    sum = cadd_d(sum, cmul_d((double_complex){__real__(A[k + i * lda]), 0.0}, x[ix]));
                }
                ix += incx;
            }
            int jx = (i + 1) * incx;
            for (int j = i + 1; j < fmin(i + k + 1.0, (double)n); j++) {
                sum = cadd_d(sum, cmul_d(conj_d(A[j - i - 1 + i * lda]), x[jx]));
                jx += incx;
            }
            y[iy] = cadd_d(y[iy], cmul_d(alpha, sum));
            iy += incy;
        }
    } else {
        int iy = 0;
        for (int i = 0; i < n; i++) {
            double _Complex sum; __real__(sum) = 0.0; __imag__(sum) = 0.0;
            int ix = fmax(0.0, (double)(i - k)) * incx;
            for (int j = fmax(0, i - k); j < i; j++) {
                sum = cadd_d(sum, cmul_d(conj_d(A[i - j - 1 + j * lda]), x[ix]));
                ix += incx;
            }
            sum = cadd_d(sum, cmul_d((double_complex){__real__(A[i * lda]), 0.0}, x[ix]));
            ix += incx;
            for (int j = i + 1; j <= fmin((double)(i + k), (double)(n - 1)); j++) {
                sum = cadd_d(sum, cmul_d(A[j - i + i * lda], x[ix]));
                ix += incx;
            }
            y[iy] = cadd_d(y[iy], cmul_d(alpha, sum));
            iy += incy;
        }
    }
}


