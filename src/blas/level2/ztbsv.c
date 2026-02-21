/**
#include "blas_complex.h"
 * @file ztbsv.c
 * @brief Reference implementation of ZTBSV (Complex double precision Triangular banded solve)
 *
 * ZTBSV: x := A^(-1)*x where A is triangular banded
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
 * Complex double precision Triangular banded solve
 */
void ztbsv_ref(char uplo, char trans, char diag, int n, int k, const double_complex *A, int lda,
               double_complex *x, int incx) {
    
    if (n <= 0) return;
    
    if (uplo == 'U' || uplo == 'u') {
        int ix = (n - 1) * incx;
        for (int i = n - 1; i >= 0; i--) {
            double_complex sum = x[ix];
            int jx = (n - 1) * incx;
            int jmax = (i + k >= n) ? (n - 1 - i) : k;
            for (int j = 1; j <= jmax; j++) {
                if (i + j < n) {
                    sum = csub_d(sum, cmul_d(A[k - j + i * lda], x[jx]));
                    jx -= incx;
                }
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_d(sum, A[k + i * lda]);
            } else {
                x[ix] = sum;
            }
            ix -= incx;
        }
    } else {
        int ix = 0;
        for (int i = 0; i < n; i++) {
            double_complex sum = x[ix];
            int jx = 0;
            int jmax = (i < k) ? i : k;
            for (int j = 1; j <= jmax; j++) {
                if (i - j >= 0) {
                    sum = csub_d(sum, cmul_d(A[j + i * lda], x[jx]));
                    jx += incx;
                }
            }
            if (diag == 'N' || diag == 'n') {
                x[ix] = cdiv_d(sum, A[i * lda]);
            } else {
                x[ix] = sum;
            }
            ix += incx;
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztbsv_(char *uplo, char *trans, char *diag, int *n, int *k, double_complex *a, int *lda,
                           double_complex *x, int *incx) {
    if (!uplo || !trans || !diag || !n || !k || !a || !lda || !x || !incx)
        return;
    ztbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

