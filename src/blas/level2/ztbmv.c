/**
#include "blas_complex.h"
 * @file ztbmv.c
 * @brief Reference implementation of ZTBMV (Complex double precision Triangular banded matrix-vector)
 *
 * ZTBMV: x := A*x where A is triangular banded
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
 * Complex double precision Triangular banded matrix-vector multiply
 */
void ztbmv_ref(char uplo, char trans, char diag, int n, int k, const double_complex *A, int lda,
               double_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        /* Upper triangular banded */
        int ix = 0;
        for (int i = 0; i < n; i++) {
            double_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_d(A[k + i * lda], x[ix]);
            int jx = 0;
            int jmax = (i < k) ? i : k;
            for (int j = 0; j < jmax; j++) {
                sum = cadd_d(sum, cmul_d(A[k - i + j + i * lda], x[jx]));
                jx += incx;
            }
            x[ix] = sum;
            ix += incx;
        }
    } else {
        /* Lower triangular banded */
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            double_complex sum = (diag == 'U' || diag == 'u') ? x[ix] : cmul_d(A[i * lda], x[ix]);
            int jx = (n - 1) * incx;
            int jmin = (i + k >= n) ? (n - 1 - i) : k;
            for (int j = 0; j < jmin; j++) {
                sum = cadd_d(sum, cmul_d(A[j + 1 + i * lda], x[jx]));
                jx -= incx;
            }
            x[ix] = sum;
            ix -= incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztbmv_(char *uplo, char *trans, char *diag, int *n, int *k, double_complex *a, int *lda,
                           double_complex *x, int *incx) {
    if (!uplo || !trans || !diag || !n || !k || !a || !lda || !x || !incx)
        return;
    ztbmv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

