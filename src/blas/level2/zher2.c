/**
#include "blas_complex.h"
 * @file zher2.c
 * @brief Reference implementation of ZHER2 (Complex double precision Hermitian rank-2)
 *
 * ZHER2: A := A + alpha*x*conj(y)^T + conj(alpha)*y*conj(x)^T
 */
#include <complex.h>
#include <blas_reference.h>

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
 * Complex double precision Hermitian rank-2 update
 */
void zher2_ref(char uplo, int n, double_complex alpha, const double_complex *x, int incx,
               const double_complex *y, int incy, double_complex *A, int lda) {
    
    if (n <= 0) return;
    if (__real__(alpha) == 0.0 && __imag__(alpha) == 0.0) return;
    
    double_complex conj_alpha = conj_d(alpha);
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle */
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            double_complex xi = x[ix];
            double_complex yi = y[iy];
            
            int jx = 0, jy = 0;
            for (int j = i; j < n; j++) {
                double_complex term1 = cmul_d(alpha, cmul_d(xi, conj_d(y[jy])));
                double_complex term2 = cmul_d(conj_alpha, cmul_d(yi, conj_d(x[jx])));
                A[i + j * lda] = cadd_d(A[i + j * lda], cadd_d(term1, term2));
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    } else {
        /* Lower triangle */
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            double_complex xi = x[ix];
            double_complex yi = y[iy];
            
            int jx = 0, jy = 0;
            for (int j = 0; j <= i; j++) {
                double_complex term1 = cmul_d(alpha, cmul_d(xi, conj_d(y[jy])));
                double_complex term2 = cmul_d(conj_alpha, cmul_d(yi, conj_d(x[jx])));
                A[i + j * lda] = cadd_d(A[i + j * lda], cadd_d(term1, term2));
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    }
}


