/**
#include "blas_complex.h"
 * @file cspr2.c
 * @brief Reference implementation of CSPR2 (Complex single precision Symmetric packed rank-2)
 *
 * CSPR2: AP := AP + alpha*x*y^T + conj(alpha)*y*x^T (Symmetric packed rank-2 update)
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
 * Complex single precision Symmetric rank-2 update (packed storage)
 */
void cspr2_ref(char uplo, int n, float_complex alpha, const float_complex *x, int incx,
               const float_complex *y, int incy, float_complex *AP) {
    if (n <= 0) return;
    if (__real__(alpha) == 0.0f && __imag__(alpha) == 0.0f) return;
    
    float_complex conj_alpha = conj_f(alpha);
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangle packed */
        int kk = 0;
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            float_complex yi = y[iy];
            
            int jx = 0, jy = 0;
            for (int j = 0; j <= i; j++) {
                float_complex term1 = cmul_f(alpha, cmul_f(xi, y[jy]));
                float_complex term2 = cmul_f(conj_alpha, cmul_f(yi, x[jx]));
                AP[kk] = cadd_f(AP[kk], cadd_f(term1, term2));
                kk++;
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    } else {
        /* Lower triangle packed */
        int kk = 0;
        int ix = 0, iy = 0;
        for (int i = 0; i < n; i++) {
            float_complex xi = x[ix];
            float_complex yi = y[iy];
            
            int jx = ix, jy = iy;
            for (int j = i; j < n; j++) {
                float_complex term1 = cmul_f(alpha, cmul_f(xi, y[jy]));
                float_complex term2 = cmul_f(conj_alpha, cmul_f(yi, x[jx]));
                AP[kk] = cadd_f(AP[kk], cadd_f(term1, term2));
                kk++;
                jx += incx;
                jy += incy;
            }
            ix += incx;
            iy += incy;
        }
    }
}


