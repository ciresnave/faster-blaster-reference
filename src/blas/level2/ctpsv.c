/**
#include "blas_complex.h"
 * @file ctpsv.c
 * @brief Reference implementation of CTPSV (Complex single precision Packed triangular solve)
 *
 * CTPSV: x := A^(-1)*x where A is triangular packed
 */
#include <blas_reference.h>

static inline float_complex cmul_f(float_complex a, float_complex b) {
    return (float_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
static inline float_complex cdiv_f(float_complex a, float_complex b) {
    float denom = __real__(b) * __real__(b) + __imag__(b) * __imag__(b);
    return (float_complex){
        (__real__(a) * __real__(b) + __imag__(a) * __imag__(b)) / denom,
        (__imag__(a) * __real__(b) - __real__(a) * __imag__(b)) / denom
    };
}
static inline float_complex csub_f(float_complex a, float_complex b) {
    return (float_complex){__real__(a) - __real__(b), __imag__(a) - __imag__(b)};
}
/**
 * Complex single precision Packed triangular solve
 */
void ctpsv_ref(char uplo, char trans, char diag, int n, const float_complex *AP,
               float_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int kk = n * (n + 1) / 2 - 1;
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            float_complex sum = x[ix];
            int jx = (n - 1) * incx;
            for (int j = n - 1; j > i; j--) {
                sum = csub_f(sum, cmul_f(AP[kk - (n - 1 - j)], x[jx]));
                jx -= incx;
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_f(sum, AP[kk]);
            } else {
                x[ix] = sum;
            }
            kk -= (n - i);
            ix -= incx;
        }
    } else {
        int kk = 0;
        int ix = 0;
        for (int i = 0; i < n; i++) {
            float_complex sum = x[ix];
            int jx = 0;
            for (int j = 0; j < i; j++) {
                sum = csub_f(sum, cmul_f(AP[kk + j + 1], x[jx]));
                jx += incx;
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_f(sum, AP[kk]);
            } else {
                x[ix] = sum;
            }
            kk += i + 2;
            ix += incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ctpsv_(char *uplo, char *trans, char *diag, int *n, float_complex *ap, float_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx)
        return;
    ctpsv_ref(*uplo, *trans, *diag, *n, ap, x, *incx);
}

