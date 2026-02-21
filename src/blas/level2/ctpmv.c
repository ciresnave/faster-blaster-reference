/**
#include "blas_complex.h"
 * @file ctpmv.c
 * @brief Reference implementation of CTPMV (Complex single precision Packed triangular matrix-vector)
 *
 * CTPMV: x := A*x where A is triangular packed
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
 * Complex single precision Packed triangular matrix-vector multiply
 */
void ctpmv_ref(char uplo, char trans, char diag, int n, const float_complex *AP,
               float_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int kk = 0;
        int ix = 0;
        for (int i = 0; i < n; i++) {
            float_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_f(AP[kk], x[ix]);
            int jx = 0;
            for (int j = 0; j < i; j++) {
                sum = cadd_f(sum, cmul_f(AP[kk + j + 1], x[jx]));
                jx += incx;
            }
            x[ix] = sum;
            kk += i + 1;
            ix += incx;
        }
    } else {
        int kk = n * (n + 1) / 2 - 1;
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            float_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_f(AP[kk], x[ix]);
            int jx = (n - 1) * incx;
            for (int j = n - 1; j > i; j--) {
                sum = cadd_f(sum, cmul_f(AP[kk - (n - 1 - j)], x[jx]));
                jx -= incx;
            }
            x[ix] = sum;
            kk -= (n - i);
            ix -= incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ctpmv_(char *uplo, char *trans, char *diag, int *n, float_complex *ap, float_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx)
        return;
    ctpmv_ref(*uplo, *trans, *diag, *n, ap, x, *incx);
}

