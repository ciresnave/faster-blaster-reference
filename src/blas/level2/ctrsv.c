#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

/* Helper function for complex conjugation */
static inline float_complex conj_c(float_complex a) {
    return (float_complex){__real__(a), -__imag__(a)};
}

/* Complex single precision triangular system solve (C calling convention) */
__attribute__((noinline)) void ctrsv_ref(char uplo, char trans, char diag, int n, const float_complex *A, int lda,
                                         float_complex *x, int incx) {
    if (n <= 0)
        return;

    int upper = (uplo == 'U' || uplo == 'u');
    int do_conj = (trans == 'C' || trans == 'c');
    int do_trans = (trans == 'T' || trans == 't' || do_conj);
    int nounit = (diag == 'N' || diag == 'n');

    if (!do_trans) {
        /* Non-transpose case: A*x=b, solve for x (update in place) */
        if (upper) {
            int jx = (incx > 0) ? (n - 1) * incx : 0;
            for (int j = n - 1; j >= 0; j--) {
                float_complex xj = x[jx];
                if (nounit) {
                    xj /= A[j + j * lda];
                }
                int ix = jx;
                for (int i = j - 1; i >= 0; i--) {
                    ix -= incx;
                    x[ix] -= xj * A[i + j * lda];
                }
                x[jx] = xj;
                jx -= incx;
            }
        } else {
            int jx = (incx > 0) ? 0 : (1 - n) * incx;
            for (int j = 0; j < n; j++) {
                float_complex xj = x[jx];
                if (nounit) {
                    xj /= A[j + j * lda];
                }
                int ix = jx + incx;
                for (int i = j + 1; i < n; i++) {
                    x[ix] -= xj * A[i + j * lda];
                    ix += incx;
                }
                x[jx] = xj;
                jx += incx;
            }
        }
    } else {
        /* Transpose or conjugate transpose case: A^T*x=b or A^H*x=b */
        if (upper) {
            int jx = (incx > 0) ? 0 : (1 - n) * incx;
            for (int j = 0; j < n; j++) {
                float_complex temp = x[jx];
                int ix = (incx > 0) ? 0 : (1 - n) * incx;
                for (int i = 0; i < j; i++) {
                    float_complex aji = do_conj ? conj_c(A[i + j * lda]) : A[i + j * lda];
                    temp -= aji * x[ix];
                    ix += incx;
                }
                if (nounit) {
                    float_complex ajj = do_conj ? conj_c(A[j + j * lda]) : A[j + j * lda];
                    temp /= ajj;
                }
                x[jx] = temp;
                jx += incx;
            }
        } else {
            int jx = (incx > 0) ? (n - 1) * incx : 0;
            for (int j = n - 1; j >= 0; j--) {
                float_complex temp = x[jx];
                int ix = (incx > 0) ? (n - 1) * incx : 0;
                for (int i = n - 1; i > j; i--) {
                    float_complex aji = do_conj ? conj_c(A[i + j * lda]) : A[i + j * lda];
                    temp -= aji * x[ix];
                    if (incx > 0)
                        ix -= incx;
                    else
                        ix += (-incx);
                }
                if (nounit) {
                    float_complex ajj = do_conj ? conj_c(A[j + j * lda]) : A[j + j * lda];
                    temp /= ajj;
                }
                x[jx] = temp;
                jx -= incx;
            }
        }
    }
}

/* Fortran wrapper (pass-by-reference convention) */
BLAS_L2_KERNEL void ctrsv_(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx)
        return;
    ctrsv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

/* ctrsv: no-underscore C alias for Fortran-convention ctrsv_ */
void ctrsv(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x,
                           int *incx) {
    ctrsv_(uplo, trans, diag, n, a, lda, x, incx);
}
