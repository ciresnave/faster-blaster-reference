#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

/* Helper function for complex conjugation */
static inline double_complex conj_z(double_complex a) {
    return (double_complex){__real__(a), -__imag__(a)};
}

/* Complex double precision triangular matrix-vector multiply (C calling convention) */
__attribute__((noinline)) void ztrmv_ref(char uplo, char trans, char diag, int n, const double_complex *A, int lda,
                                         double_complex *x, int incx) {
    if (n <= 0)
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int do_conj = (trans == 'C' || trans == 'c');
    int do_trans = (trans == 'T' || trans == 't' || do_conj);
    int nounit = (diag == 'N' || diag == 'n');

    if (!do_trans) {
        /* Non-transpose case: x := A*x */
        if (upper) {
            int jx = (incx > 0) ? (n - 1) * incx : 0;
            for (int j = n - 1; j >= 0; j--) {
                double_complex temp = x[jx];
                int ix = jx;
                for (int i = j - 1; i >= 0; i--) {
                    ix -= incx;
                    temp += A[i + j * lda] * x[ix];
                }
                if (nounit) {
                    temp *= A[j + j * lda];
                }
                x[jx] = temp;
                jx -= incx;
            }
        } else {
            int jx = (incx > 0) ? 0 : (1 - n) * incx;
            for (int j = 0; j < n; j++) {
                double_complex temp = x[jx];
                int ix = jx + incx;
                for (int i = j + 1; i < n; i++) {
                    temp += A[i + j * lda] * x[ix];
                    ix += incx;
                }
                if (nounit) {
                    temp *= A[j + j * lda];
                }
                x[jx] = temp;
                jx += incx;
            }
        }
    } else {
        /* Transpose or conjugate transpose case: x := A^T*x or A^H*x */
        if (upper) {
            int jx = (incx > 0) ? 0 : (1 - n) * incx;
            for (int j = 0; j < n; j++) {
                double_complex temp = x[jx];
                if (nounit) {
                    temp *= do_conj ? conj_z(A[j + j * lda]) : A[j + j * lda];
                }
                int ix = jx + incx;
                for (int i = j + 1; i < n; i++) {
                    double_complex aij = do_conj ? conj_z(A[j + i * lda]) : A[j + i * lda];
                    temp += aij * x[ix];
                    ix += incx;
                }
                x[jx] = temp;
                jx += incx;
            }
        } else {
            int jx = (incx > 0) ? (n - 1) * incx : 0;
            for (int j = n - 1; j >= 0; j--) {
                double_complex temp = x[jx];
                if (nounit) {
                    temp *= do_conj ? conj_z(A[j + j * lda]) : A[j + j * lda];
                }
                int ix = jx - incx;
                for (int i = j - 1; i >= 0; i--) {
                    double_complex aij = do_conj ? conj_z(A[j + i * lda]) : A[j + i * lda];
                    temp += aij * x[ix];
                    ix -= incx;
                }
                x[jx] = temp;
                jx -= incx;
            }
        }
    }
}

/* Fortran wrapper (pass-by-reference convention) */
BLAS_L2_KERNEL void ztrmv_(char *uplo, char *trans, char *diag, int *n, double_complex *a, int *lda, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx)
        return;
    ztrmv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

/* ztrmv: no-underscore C alias for Fortran-convention ztrmv_ */
void ztrmv(char *uplo, char *trans, char *diag, int *n, double_complex *a, int *lda, double_complex *x,
                           int *incx) {
    ztrmv_(uplo, trans, diag, n, a, lda, x, incx);
}
