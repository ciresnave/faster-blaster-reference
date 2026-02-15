#include "../../../include/blas_attributes.h"
#include "blas_complex.h"
#include <complex.h>
/* ctrmv - Triangular matrix-vector multiply (complex single) */
BLAS_L2_KERNEL void ctrmv_(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x,
                           int *incx) {
    int i, j, ix, jx;
    float_complex temp;
    int upper = (*uplo == 'U' || *uplo == 'u');
    int do_conj = (*trans == 'C' || *trans == 'c');
    int do_trans = (*trans == 'T' || *trans == 't' || do_conj);
    int nounit = (*diag == 'N' || *diag == 'n');
    if (*n == 0)
        return;
    if (!do_trans) {
        if (upper) {
            jx = (*incx > 0) ? (*n - 1) * (*incx) : 0;
            for (j = *n - 1; j >= 0; j--) {
                temp = x[jx];
                ix = jx;
                for (i = j - 1; i >= 0; i--) {
                    ix -= *incx;
                    temp += a[i + j * (*lda)] * x[ix];
                }
                if (nounit)
                    temp *= a[j + j * (*lda)];
                x[jx] = temp;
                jx -= *incx;
            }
        } else {
            jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
            for (j = 0; j < *n; j++) {
                temp = x[jx];
                ix = jx + *incx;
                for (i = j + 1; i < *n; i++) {
                    temp += a[i + j * (*lda)] * x[ix];
                    ix += *incx;
                }
                if (nounit)
                    temp *= a[j + j * (*lda)];
                x[jx] = temp;
                jx += *incx;
            }
        }
    } else {
        if (upper) {
            jx = (*incx > 0) ? 0 : (1 - *n) * (*incx);
            for (j = 0; j < *n; j++) {
                temp = x[jx];
                if (nounit)
                    temp *= do_conj ? (__real__(a[j + j * (*lda)]) - __imag__(a[j + j * (*lda)]) * 1.0fi)
                                    : a[j + j * (*lda)];
                ix = jx + *incx;
                for (i = j + 1; i < *n; i++) {
                    temp += (do_conj ? (__real__(a[j + i * (*lda)]) - __imag__(a[j + i * (*lda)]) * 1.0fi)
                                     : a[j + i * (*lda)]) *
                            x[ix];
                    ix += *incx;
                }
                x[jx] = temp;
                jx += *incx;
            }
        } else {
            jx = (*incx > 0) ? (*n - 1) * (*incx) : 0;
            for (j = *n - 1; j >= 0; j--) {
                temp = x[jx];
                if (nounit)
                    temp *= do_conj ? (__real__(a[j + j * (*lda)]) - __imag__(a[j + j * (*lda)]) * 1.0fi)
                                    : a[j + j * (*lda)];
                ix = jx;
                for (i = j - 1; i >= 0; i--) {
                    ix -= *incx;
                    temp += (do_conj ? (__real__(a[j + i * (*lda)]) - __imag__(a[j + i * (*lda)]) * 1.0fi)
                                     : a[j + i * (*lda)]) *
                            x[ix];
                }
                x[jx] = temp;
                jx -= *incx;
            }
        }
    }
}
