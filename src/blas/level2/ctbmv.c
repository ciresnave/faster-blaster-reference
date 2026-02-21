/**
#include "blas_complex.h"
 * @file ctbmv.c
 * @brief Reference implementation of CTBMV (Complex single precision Triangular banded matrix-vector)
 *
 * CTBMV: x := A*x where A is triangular banded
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
 * Complex single precision Triangular banded matrix-vector multiply
 */
void ctbmv_ref(char uplo, char trans, char diag, int n, int k, const float_complex *A, int lda,
               float_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangular banded */
        int ix = 0;
        for (int i = 0; i < n; i++) {
            float_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_f(A[k + i * lda], x[ix]);
            int jx = 0;
            int jmax = (i < k) ? i : k;
            for (int j = 0; j < jmax; j++) {
                sum = cadd_f(sum, cmul_f(A[k - i + j + i * lda], x[jx]));
                jx += incx;
            }
            x[ix] = sum;
            ix += incx;
        }
    } else {
        /* Lower triangular banded */
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            float_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_f(A[i * lda], x[ix]);
            int jx = (n - 1) * incx;
            int jmin = (i + k >= n) ? (n - 1 - i) : k;
            for (int j = 0; j < jmin; j++) {
                sum = cadd_f(sum, cmul_f(A[j + 1 + i * lda], x[jx]));
                jx -= incx;
            }
            x[ix] = sum;
            ix -= incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ctbmv_(char *uplo, char *trans, char *diag, int *n, int *k, float_complex *a, int *lda,
                           float_complex *x, int *incx) {
    if (!uplo || !trans || !diag || !n || !k || !a || !lda || !x || !incx)
        return;
    ctbmv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

