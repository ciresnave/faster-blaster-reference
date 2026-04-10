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

/* ztrsv - Triangular system solve (complex double) */
__attribute__((noinline)) void ztrsv_ref(char uplo, char trans, char diag, int n, const double_complex *a, int lda,
                                         double_complex *x, int incx) {
    int upper;
    int unit_diag;
    int solve_upper;
    int x_start;
    double_complex *rhs;

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    solve_upper = (trans == 'N' || trans == 'n') ? upper : !upper;
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    rhs = (double_complex *)malloc((size_t)n * sizeof(*rhs));

    if (!rhs) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        rhs[i] = x[x_start + (i * incx)];
    }

    if (solve_upper) {
        for (int row = n - 1; row >= 0; --row) {
            double_complex sum = rhs[row];

            for (int col = row + 1; col < n; ++col) {
                double_complex a_val = op_triangular_dense_entry_d(a, lda, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                double_complex diag_val = op_triangular_dense_entry_d(a, lda, upper, 0, trans, row, row);
                sum /= diag_val;
            }

            rhs[row] = sum;
        }
    } else {
        for (int row = 0; row < n; ++row) {
            double_complex sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                double_complex a_val = op_triangular_dense_entry_d(a, lda, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                double_complex diag_val = op_triangular_dense_entry_d(a, lda, upper, 0, trans, row, row);
                sum /= diag_val;
            }

            rhs[row] = sum;
        }
    }

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = rhs[i];
    }

    free(rhs);
}

/* Fortran wrapper */
BLAS_L2_KERNEL void ztrsv_(char *uplo, char *trans, char *diag, int *n, double_complex *a, int *lda, double_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx) {
        return;
    }
    ztrsv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

