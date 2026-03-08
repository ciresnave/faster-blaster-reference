#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

/* Helper: Complex conjugation for double precision */
static inline double_complex conj_z(double_complex a) {
    return (double_complex){__real__(a), -__imag__(a)};
}

/* ztrsv - Triangular system solve (complex double) */
__attribute__((noinline)) void ztrsv_ref(char uplo, char trans, char diag, int n, const double_complex *A, int lda,
                                         double_complex *x, int incx) {
    int i, j, ix, jx;
    double_complex temp;
    int upper = (uplo == 'U' || uplo == 'u');
    int do_conj = (trans == 'C' || trans == 'c');
    int do_trans = (trans == 'T' || trans == 't' || do_conj);
    int nounit = (diag == 'N' || diag == 'n');

    if (n == 0)
        return;

    if (!do_trans) {
        /* Non-transpose: x := inv(A) * x */
        if (upper) {
            /* Upper triangular, backward iteration */
            jx = (incx > 0) ? (n - 1) * incx : 0;
            for (j = n - 1; j >= 0; j--) {
                if (nounit)
                    x[jx] /= A[j + j * lda];
                temp = x[jx];
                ix = jx;
                for (i = j - 1; i >= 0; i--) {
                    ix -= incx;
                    x[ix] -= temp * A[i + j * lda];
                }
                jx -= incx;
            }
        } else {
            /* Lower triangular, forward iteration */
            jx = (incx > 0) ? 0 : (1 - n) * incx;
            for (j = 0; j < n; j++) {
                if (nounit)
                    x[jx] /= A[j + j * lda];
                temp = x[jx];
                ix = jx + incx;
                for (i = j + 1; i < n; i++) {
                    x[ix] -= temp * A[i + j * lda];
                    ix += incx;
                }
                jx += incx;
            }
        }
    } else {
        /* Transpose (or conjugate transpose): x := inv(A^T) * x or x := inv(A^H) * x */
        if (upper) {
            /* Upper triangular, forward iteration */
            jx = (incx > 0) ? 0 : (1 - n) * incx;
            for (j = 0; j < n; j++) {
                temp = x[jx];
                ix = (incx > 0) ? 0 : (1 - n) * incx;
                for (i = 0; i < j; i++) {
                    double_complex aij = do_conj ? conj_z(A[i + j * lda]) : A[i + j * lda];
                    temp -= aij * x[ix];
                    ix += incx;
                }
                double_complex diag_elem = do_conj ? conj_z(A[j + j * lda]) : A[j + j * lda];
                if (nounit)
                    temp /= diag_elem;
                x[jx] = temp;
                jx += incx;
            }
        } else {
            /* Lower triangular, backward iteration */
            jx = (incx > 0) ? (n - 1) * incx : 0;
            for (j = n - 1; j >= 0; j--) {
                temp = x[jx];
                ix = (incx > 0) ? (n - 1) * incx : 0;
                for (i = n - 1; i > j; i--) {
                    double_complex aij = do_conj ? conj_z(A[i + j * lda]) : A[i + j * lda];
                    temp -= aij * x[ix];
                    ix -= incx;
                }
                double_complex diag_elem = do_conj ? conj_z(A[j + j * lda]) : A[j + j * lda];
                if (nounit)
                    temp /= diag_elem;
                x[jx] = temp;
                jx -= incx;
            }
        }
    }
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztrsv_(char *uplo, char *trans, char *diag, int *n, double_complex *a, int *lda, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx)
        return;
    ztrsv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

