/**
#include "blas_complex.h"
 * @file zsyr2.c
 * @brief Reference implementation of ZSYR2 (Complex double precision Symmetric rank-2 update)
 *
 * ZSYR2: A := A + alpha*x*y^T + y*x^T (Symmetric rank-2 update)
 */
#include <blas_reference.h>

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
 * Complex double precision Symmetric rank-2 update
 */
void zsyr2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
               const double_complex *y, int incy, double_complex *A, int lda) {
    int x_start;
    int y_start;

    if (n <= 0) {
        return;
    }
    if (incx == 0 || incy == 0) {
        return;
    }
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) {
        return;
    }

    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    y_start = (incy > 0) ? 0 : (1 - n) * incy;

    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle: A[i + j*lda] for i <= j (row <= col) */
        int jx = x_start;
        int jy = y_start;
        for (int j = 0; j < n; j++) {
            double_complex xj = x[jx];
            double_complex yj = y[jy];
            int ix = x_start;
            int iy = y_start;
            for (int i = 0; i <= j; i++) {
                double_complex term1 = cmul_d(alpha, cmul_d(x[ix], yj));
                double_complex term2 = cmul_d(alpha, cmul_d(y[iy], xj));
                A[i + (j * lda)] = cadd_d(A[i + (j * lda)], cadd_d(term1, term2));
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
            double_complex xi = x[ix];
            double_complex yi = y[iy];

            int jx = x_start;
            int jy = y_start;
            for (int j = 0; j <= i; j++) {
                double_complex term1 = cmul_d(alpha, cmul_d(xi, y[jy]));
                double_complex term2 = cmul_d(alpha, cmul_d(yi, x[jx]));
                A[i + (j * lda)] = cadd_d(A[i + (j * lda)], cadd_d(term1, term2));
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    }
}


