/**
#include "blas_complex.h"
 * @file csyr2.c
 * @brief Reference implementation of CSYR2 (Complex single precision Symmetric rank-2 update)
 *
 * CSYR2: A := A + alpha*x*y^T + y*x^T (Symmetric rank-2 update)
 */
#include <blas_reference.h>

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
 * Complex single precision Symmetric rank-2 update
 */
void csyr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
               const float_complex *y, int incy, float_complex *A, int lda) {
    int x_start;
    int y_start;

    if (n <= 0) {
        return;
    }
    if (incx == 0 || incy == 0) {
        return;
    }
    if (__real__(alpha) == 0.0F && __imag__(alpha) == 0.0F) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle: A[i + j*lda] for i <= j (row <= col) */
        int jx = x_start;
        int jy = y_start;
        for (int j = 0; j < n; j++) {
            float_complex xj = x[jx];
            float_complex yj = y[jy];
            int ix = x_start;
            int iy = y_start;
            for (int i = 0; i <= j; i++) {
                float_complex term1 = cmul_f(alpha, cmul_f(x[ix], yj));
                float_complex term2 = cmul_f(alpha, cmul_f(y[iy], xj));
                A[i + (j * lda)] = cadd_f(A[i + (j * lda)], cadd_f(term1, term2));
                ix += incx;
                iy += incy;
            }
            jx += incx;
            jy += incy;
        }
    } else {
        int ix = x_start;
        int iy = y_start;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            float_complex yi = y[iy];

            int jx = x_start;
            int jy = y_start;
            for (int j = 0; j <= i; j++) {
                float_complex term1 = cmul_f(alpha, cmul_f(xi, y[jy]));
                float_complex term2 = cmul_f(alpha, cmul_f(yi, x[jx]));
                A[i + (j * lda)] = cadd_f(A[i + (j * lda)], cadd_f(term1, term2));
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    }
}


