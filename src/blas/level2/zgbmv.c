/**
#include "blas_complex.h"
 * @file zgbmv.c
 * @brief ZGBMV: y := alpha*A*x + beta*y (general banded)
 */
#include <complex.h>
#include <blas_reference.h>

static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){__real__(a)*__real__(b) - __imag__(a)*__imag__(b), __real__(a)*__imag__(b) + __imag__(a)*__real__(b)};
}
static inline double_complex cadd_d(double_complex a, double_complex b) {
    return (double_complex){__real__(a)+__real__(b), __imag__(a)+__imag__(b)};
}
void zgbmv_ref(char trans, int m, int n, int kl, int ku, double_complex alpha, const double_complex *A,
               int lda, const double_complex *x, int incx, double_complex beta, double_complex *y, int incy) {
    if (m <= 0 || n <= 0) return;
    int len_y = (trans == 'N' || trans == 'n') ? m : n;
    int iy = 0;
    if (__real__(beta) == 0.0 && __imag__(beta) == 0.0) {
        for (int i = 0; i < len_y; i++) { __real__(y[iy]) = __imag__(y[iy]) = 0.0; iy += incy; }
    } else if (__real__(beta) != 1.0 || __imag__(beta) != 0.0) {
        iy = 0;
        for (int i = 0; i < len_y; i++) { y[iy] = cmul_d(beta, y[iy]); iy += incy; }
    }
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) return;
    
    iy = 0;
    for (int i = 0; i < m; i++) {
        double _Complex sum; __real__(sum) = 0.0; __imag__(sum) = 0.0;
        int jstart = (i - kl > 0) ? (i - kl) : 0;
        int jend = (i + ku < n) ? (i + ku) : (n - 1);
        int jx = jstart * incx;
        for (int j = jstart; j <= jend; j++) {
            int k = ku + i - j;
            if (k >= 0 && k < lda) {
                sum = cadd_d(sum, cmul_d(A[k + i * lda], x[jx]));
            }
            jx += incx;
        }
        y[iy] = cadd_d(y[iy], cmul_d(alpha, sum));
        iy += incy;
    }
}


