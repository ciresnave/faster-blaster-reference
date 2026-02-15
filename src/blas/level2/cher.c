/**
#include "blas_complex.h"
 * @file cher.c
 * @brief Reference implementation of CHER (Complex single precision Hermitian rank-1 update)
 *
 * CHER: A := A + alpha*x*conj(x)^T (Hermitian rank-1 update)
 */
#include <complex.h>
#include <blas_reference.h>

static inline float_complex conj_f(float_complex a) {
    return (float_complex){__real__(a), -__imag__(a)};
}
static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
/**
 * Complex single precision Hermitian rank-1 update
 */
void cher_ref(char uplo, int n, float alpha, const float_complex *x, int incx, float_complex *A, int lda) {
    
    if (n <= 0) return;
    if (alpha == 0.0f) return;
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle */
        int ix = 0;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            int jx = ix;
            for (int j = i; j < n; j++) {
                float_complex prod = cmul_f(xi, cmul_f((float_complex){alpha, 0.0f}, conj_f(x[jx])));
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
            float_complex xi = x[ix];
            int jx = 0;
            for (int j = 0; j <= i; j++) {
                float_complex prod = cmul_f(xi, cmul_f((float_complex){alpha, 0.0f}, conj_f(x[jx])));
                __real__(A[i + j * lda]) += __real__(prod);
                __imag__(A[i + j * lda]) += __imag__(prod);
                jx += incx;
            }
            ix += incx;
        }
    }
}


