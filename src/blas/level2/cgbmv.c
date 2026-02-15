/**
#include "blas_complex.h"
 * @file cgbmv.c
 * @brief CGBMV: y := alpha*A*x + beta*y (general banded)
 */
#include <complex.h>
#include <blas_reference.h>

static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a)*__real__(b) - __imag__(a)*__imag__(b), __real__(a)*__imag__(b) + __imag__(a)*__real__(b)};
}
static inline float_complex cadd_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a)+__real__(b), __imag__(a)+__imag__(b)};
}
void cgbmv_ref(char trans, int m, int n, int kl, int ku, float_complex alpha, const float_complex *A,
               int lda, const float_complex *x, int incx, float_complex beta, float_complex *y, int incy) {
    if (m <= 0 || n <= 0) return;
    int len_y = (trans == 'N' || trans == 'n') ? m : n;
    int iy = 0;
    if (__real__(beta) == 0.0f && __imag__(beta) == 0.0f) {
        for (int i = 0; i < len_y; i++) { __real__(y[iy]) = __imag__(y[iy]) = 0.0f; iy += incy; }
    } else if (__real__(beta) != 1.0f || __imag__(beta) != 0.0f) {
        iy = 0;
        for (int i = 0; i < len_y; i++) { y[iy] = cmul_f(beta, y[iy]); iy += incy; }
    }
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) return;
    
    iy = 0;
    for (int i = 0; i < m; i++) {
        float _Complex sum; __real__(sum) = 0.0f; __imag__(sum) = 0.0f;
        int jstart = (i - kl > 0) ? (i - kl) : 0;
        int jend = (i + ku < n) ? (i + ku) : (n - 1);
        int jx = jstart * incx;
        for (int j = jstart; j <= jend; j++) {
            int k = ku + i - j;
            if (k >= 0 && k < lda) {
                sum = cadd_f(sum, cmul_f(A[k + i * lda], x[jx]));
            }
            jx += incx;
        }
        y[iy] = cadd_f(y[iy], cmul_f(alpha, sum));
        iy += incy;
    }
}


