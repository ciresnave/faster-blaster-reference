#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

#include <stdint.h>
#include <stdlib.h>

static float_complex triangular_dense_entry_f(const float_complex *a, int lda, int upper, int unit_diag, int row,
                                              int col) {
    if (row == col) {
        return unit_diag ? (float_complex)1.0F : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : (float_complex)0.0F;
    }

    return (row > col) ? a[row + (col * lda)] : (float_complex)0.0F;
}

static float_complex op_triangular_dense_entry_f(const float_complex *a, int lda, int upper, int unit_diag, char trans,
                                                 int row, int col) {
    float_complex value;

    if (trans == 'N' || trans == 'n') {
        return triangular_dense_entry_f(a, lda, upper, unit_diag, row, col);
    }

    value = triangular_dense_entry_f(a, lda, upper, unit_diag, col, row);
    if (trans == 'C' || trans == 'c') {
        value = __builtin_conjf(value);
    }

    return value;
}

/* Complex single precision triangular matrix-vector multiply (C calling convention) */
__attribute__((noinline)) void ctrmv_ref(char uplo, char trans, char diag, int n, const float_complex *a, int lda,
                                         float_complex *x, int incx) {
    int upper;
    int unit_diag;
    int x_start;
    float_complex *x_input;

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    x_input = (float_complex *)malloc((size_t)n * sizeof(*x_input));

    if (!x_input) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        x_input[i] = x[x_start + (i * incx)];
    }

    for (int row = 0; row < n; ++row) {
        float_complex sum = (float_complex)0.0F;

        for (int col = 0; col < n; ++col) {
            float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, trans, row, col);
            sum += a_val * x_input[col];
        }

        x[x_start + (row * incx)] = sum;
    }

    free(x_input);
}

/* Fortran wrapper (pass-by-reference convention) */
BLAS_L2_KERNEL void ctrmv_(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx) {
        return;
    }
    ctrmv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

/* ctrmv: no-underscore C alias for Fortran-convention ctrmv_ */
void ctrmv(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x, int *incx) {
    ctrmv_(uplo, trans, diag, n, a, lda, x, incx);
}
