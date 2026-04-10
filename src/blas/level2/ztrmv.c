#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

#include <stdint.h>
#include <stdlib.h>

static double_complex triangular_dense_entry_d(const double_complex *a, int lda, int upper, int unit_diag, int row,
                                               int col) {
    if (row == col) {
        return unit_diag ? (double_complex)1.0 : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : (double_complex)0.0;
    }

    return (row > col) ? a[row + (col * lda)] : (double_complex)0.0;
}

static double_complex op_triangular_dense_entry_d(const double_complex *a, int lda, int upper, int unit_diag,
                                                  char trans, int row, int col) {
    double_complex value;

    if (trans == 'N' || trans == 'n') {
        return triangular_dense_entry_d(a, lda, upper, unit_diag, row, col);
    }

    value = triangular_dense_entry_d(a, lda, upper, unit_diag, col, row);
    if (trans == 'C' || trans == 'c') {
        value = __builtin_conj(value);
    }

    return value;
}

/* Complex double precision triangular matrix-vector multiply (C calling convention) */
__attribute__((noinline)) void ztrmv_ref(char uplo, char trans, char diag, int n, const double_complex *a, int lda,
                                         double_complex *x, int incx) {
    int upper;
    int unit_diag;
    int x_start;
    double_complex *x_input;

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    x_input = (double_complex *)malloc((size_t)n * sizeof(*x_input));

    if (!x_input) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        x_input[i] = x[x_start + (i * incx)];
    }

    for (int row = 0; row < n; ++row) {
        double_complex sum = (double_complex)0.0;

        for (int col = 0; col < n; ++col) {
            double_complex a_val = op_triangular_dense_entry_d(a, lda, upper, unit_diag, trans, row, col);
            sum += a_val * x_input[col];
        }

        x[x_start + (row * incx)] = sum;
    }

    free(x_input);
}

/* Fortran wrapper (pass-by-reference convention) */
BLAS_L2_KERNEL void ztrmv_(char *uplo, char *trans, char *diag, int *n, double_complex *a, int *lda, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx) {
        return;
    }
    ztrmv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

/* ztrmv: no-underscore C alias for Fortran-convention ztrmv_ */
void ztrmv(char *uplo, char *trans, char *diag, int *n, double_complex *a, int *lda, double_complex *x, int *incx) {
    ztrmv_(uplo, trans, diag, n, a, lda, x, incx);
}
