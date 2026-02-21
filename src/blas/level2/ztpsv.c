/**
#include "blas_complex.h"
 * @file ztpsv.c
 * @brief Reference implementation of ZTPSV (Complex double precision Packed triangular solve)
 *
 * ZTPSV: x := A^(-1)*x where A is triangular packed
 */
#include <blas_reference.h>

static inline double_complex cmul_d(double_complex a, double_complex b) {
    return (double_complex){
        __real__(a) * __real__(b) - __imag__(a) * __imag__(b),
        __real__(a) * __imag__(b) + __imag__(a) * __real__(b)
    };
}
static inline double_complex cdiv_d(double_complex a, double_complex b) {
    double denom = __real__(b) * __real__(b) + __imag__(b) * __imag__(b);
    return (double_complex){
        (__real__(a) * __real__(b) + __imag__(a) * __imag__(b)) / denom,
        (__imag__(a) * __real__(b) - __real__(a) * __imag__(b)) / denom
    };
}
static inline double_complex csub_d(double_complex a, double_complex b) {
    return (double_complex){__real__(a) - __real__(b), __imag__(a) - __imag__(b)};
}
/**
 * Complex double precision Packed triangular solve
 */
void ztpsv_ref(char uplo, char trans, char diag, int n, const double_complex *AP,
               double_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int kk = n * (n + 1) / 2 - 1;
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            double_complex sum = x[ix];
            int jx = (n - 1) * incx;
            for (int j = n - 1; j > i; j--) {
                sum = csub_d(sum, cmul_d(AP[kk - (n - 1 - j)], x[jx]));
                jx -= incx;
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_d(sum, AP[kk]);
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
            double_complex sum = x[ix];
            int jx = 0;
            for (int j = 0; j < i; j++) {
                sum = csub_d(sum, cmul_d(AP[kk + j + 1], x[jx]));
                jx += incx;
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_d(sum, AP[kk]);
            } else {
                x[ix] = sum;
            }
            kk += i + 2;
            ix += incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztpsv_(char *uplo, char *trans, char *diag, int *n, double_complex *ap, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx)
        return;
    ztpsv_ref(*uplo, *trans, *diag, *n, ap, x, *incx);
}

