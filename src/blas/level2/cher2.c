/**
#include "blas_complex.h"
 * @file cher2.c
 * @brief Reference implementation of CHER2 (Complex single precision Hermitian rank-2)
 *
 * CHER2: A := A + alpha*x*conj(y)^T + conj(alpha)*y*conj(x)^T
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
static inline float_complex cadd_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a) + __real__(b), __imag__(a) + __imag__(b)};
}
/**
 * Complex single precision Hermitian rank-2 update
 */
void cher2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
               const float_complex *y, int incy, float_complex *A, int lda) {
    
    if (n <= 0) return;
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) return;
    
    float_complex conj_alpha = conj_f(alpha);
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle */
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            float_complex yi = y[iy];
            
            int jx = 0, jy = 0;
            for (int j = i; j < n; j++) {
                float_complex term1 = cmul_f(alpha, cmul_f(xi, conj_f(y[jy])));
                float_complex term2 = cmul_f(conj_alpha, cmul_f(yi, conj_f(x[jx])));
                A[i + j * lda] = cadd_f(A[i + j * lda], cadd_f(term1, term2));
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
            float_complex xi = x[ix];
            float_complex yi = y[iy];
            
            int jx = 0, jy = 0;
            for (int j = 0; j <= i; j++) {
                float_complex term1 = cmul_f(alpha, cmul_f(xi, conj_f(y[jy])));
                float_complex term2 = cmul_f(conj_alpha, cmul_f(yi, conj_f(x[jx])));
                A[i + j * lda] = cadd_f(A[i + j * lda], cadd_f(term1, term2));
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    }
}


