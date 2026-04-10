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

/* Complex single precision triangular system solve (C calling convention) */
__attribute__((noinline)) void ctrsv_ref(char uplo, char trans, char diag, int n, const float_complex *a, int lda,
                                         float_complex *x, int incx) {
    int upper;
    int unit_diag;
    int solve_upper;
    int x_start;
    float_complex *rhs;

    if (n <= 0 || incx == 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    solve_upper = (trans == 'N' || trans == 'n') ? upper : !upper;
    x_start = (incx > 0) ? 0 : (1 - n) * incx;
    rhs = (float_complex *)malloc((size_t)n * sizeof(*rhs));

    if (!rhs) {
        return;
    }

    for (int i = 0; i < n; ++i) {
        rhs[i] = x[x_start + (i * incx)];
    }

    if (solve_upper) {
        for (int row = n - 1; row >= 0; --row) {
            float_complex sum = rhs[row];

            for (int col = row + 1; col < n; ++col) {
                float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                float_complex diag_val = op_triangular_dense_entry_f(a, lda, upper, 0, trans, row, row);
                sum /= diag_val;
            }

            rhs[row] = sum;
        }
    } else {
        for (int row = 0; row < n; ++row) {
            float_complex sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                float_complex diag_val = op_triangular_dense_entry_f(a, lda, upper, 0, trans, row, row);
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

/* Fortran wrapper (pass-by-reference convention) */
BLAS_L2_KERNEL void ctrsv_(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !a || !lda || !x || !incx) {
        return;
    }
    ctrsv_ref(*uplo, *trans, *diag, *n, a, *lda, x, *incx);
}

/* ctrsv: no-underscore C alias for Fortran-convention ctrsv_ */
void ctrsv(char *uplo, char *trans, char *diag, int *n, float_complex *a, int *lda, float_complex *x, int *incx) {
    ctrsv_(uplo, trans, diag, n, a, lda, x, incx);
}
