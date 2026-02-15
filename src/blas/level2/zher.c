/**
#include "blas_complex.h"
 * @file zher.c
 * @brief Reference implementation of ZHER (Complex double precision Hermitian rank-1 update)
 *
 * ZHER: A := A + alpha*x*conj(x)^T (Hermitian rank-1 update)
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
/**
 * Complex double precision Hermitian rank-1 update
 */
void zher_ref(char uplo, int n, double alpha, const double_complex *x, int incx, double_complex *A, int lda) {
    
    if (n <= 0) return;
    if (alpha == 0.0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle */
        int ix = 0;
        for (int i = 0; i < n; i++) {
            double_complex xi = x[ix];
            int jx = ix;
            for (int j = i; j < n; j++) {
                double_complex prod = cmul_d(xi, cmul_d((double_complex){alpha, 0.0}, conj_d(x[jx])));
                __real__(A[i + j * lda]) += __real__(prod);
                __imag__(A[i + j * lda]) += __imag__(prod);
                jx += incx;
            }
            ix += incx;
        }
    } else {
        /* Lower triangle */
        int ix = 0;
        for (int i = 0; i < n; i++) {
            double_complex xi = x[ix];
            int jx = 0;
            for (int j = 0; j <= i; j++) {
                double_complex prod = cmul_d(xi, cmul_d((double_complex){alpha, 0.0}, conj_d(x[jx])));
                __real__(A[i + j * lda]) += __real__(prod);
                __imag__(A[i + j * lda]) += __imag__(prod);
                jx += incx;
            }
            ix += incx;
        }
    }
}


