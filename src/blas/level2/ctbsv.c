/**
#include "blas_complex.h"
 * @file ctbsv.c
 * @brief Reference implementation of CTBSV (Complex single precision Triangular banded solve)
 *
 * CTBSV: x := A^(-1)*x where A is triangular banded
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
 * Complex single precision Triangular banded solve
 */
void ctbsv_ref(char uplo, char trans, char diag, int n, int k, const float_complex *A, int lda,
               float_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            float_complex sum = x[ix];
            int jx = (n - 1) * incx;
            int jmax = (i + k >= n) ? (n - 1 - i) : k;
            for (int j = 1; j <= jmax; j++) {
                if (i + j < n) {
                    sum = csub_f(sum, cmul_f(A[k - j + i * lda], x[jx]));
                    jx -= incx;
                }
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_f(sum, A[k + i * lda]);
            } else {
                x[ix] = sum;
            }
            ix -= incx;
        }
    } else {
        int ix = 0;
        for (int i = 0; i < n; i++) {
            float_complex sum = x[ix];
            int jx = 0;
            int jmax = (i < k) ? i : k;
            for (int j = 1; j <= jmax; j++) {
                if (i - j >= 0) {
                    sum = csub_f(sum, cmul_f(A[j + i * lda], x[jx]));
                    jx += incx;
                }
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_f(sum, A[i * lda]);
            } else {
                x[ix] = sum;
            }
            ix += incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ctbsv_(char *uplo, char *trans, char *diag, int *n, int *k, float_complex *a, int *lda,
                           float_complex *x, int *incx) {
    if (!uplo || !trans || !diag || !n || !k || !a || !lda || !x || !incx)
        return;
    ctbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

