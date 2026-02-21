/**
#include "blas_complex.h"
 * @file ztpmv.c
 * @brief Reference implementation of ZTPMV (Complex double precision Packed triangular matrix-vector)
 *
 * ZTPMV: x := A*x where A is triangular packed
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
 * Complex double precision Packed triangular matrix-vector multiply
 */
void ztpmv_ref(char uplo, char trans, char diag, int n, const double_complex *AP,
               double_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int kk = 0;
        int ix = 0;
        for (int i = 0; i < n; i++) {
            double_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_d(AP[kk], x[ix]);
            int jx = 0;
            for (int j = 0; j < i; j++) {
                sum = cadd_d(sum, cmul_d(AP[kk + j + 1], x[jx]));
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
            double_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_d(AP[kk], x[ix]);
            int jx = (n - 1) * incx;
            for (int j = n - 1; j > i; j--) {
                sum = cadd_d(sum, cmul_d(AP[kk - (n - 1 - j)], x[jx]));
                jx -= incx;
            }
            x[ix] = sum;
            kk -= (n - i);
            ix -= incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztpmv_(char *uplo, char *trans, char *diag, int *n, double_complex *ap, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx)
        return;
    ztpmv_ref(*uplo, *trans, *diag, *n, ap, x, *incx);
}

