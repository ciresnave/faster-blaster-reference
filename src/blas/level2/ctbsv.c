/**
 * @file ctbsv.c
 * @brief Reference implementation of CTBSV (Complex single precision triangular banded solve)
 *
 * CTBSV: x := op(A)^(-1) * x where A is triangular banded and op(A) is A, A^T, or A^H.
 */

#include <blas_reference.h>
#include <stdlib.h>

static float_complex triangular_banded_entry_f(const float_complex *a, int lda, int k, int upper, int unit_diag,
                                               int row, int col) {
    if (row == col) {
        if (unit_diag) {
            return csetf(1.0F, 0.0F);
        }

        return upper ? a[k + (col * lda)] : a[col * lda];
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + (col * lda)];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + (col * lda)];
        }
    }

    return csetf(0.0F, 0.0F);
}

static float_complex op_triangular_banded_entry_f(const float_complex *a, int lda, int k, int upper, int unit_diag,
                                                  char trans, int row, int col) {
    float_complex value;

    if (trans == 'N' || trans == 'n') {
        return triangular_banded_entry_f(a, lda, k, upper, unit_diag, row, col);
    }

    value = triangular_banded_entry_f(a, lda, k, upper, unit_diag, col, row);
    if (trans == 'C' || trans == 'c') {
        value = conjf(value);
    }

    return value;
}

BLAS_L2_KERNEL void ctbsv_ref(char uplo, char trans, char diag, int n, int k, const float_complex *a, int lda,
                              float_complex *x, int incx) {
    int upper;
    int unit_diag;
    int solve_upper;
    int x_start;
    float_complex *rhs;

    if (n <= 0 || k < 0 || lda < (k + 1) || incx == 0) {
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
                float_complex a_val = op_triangular_banded_entry_f(a, lda, k, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                float_complex diag_val = op_triangular_banded_entry_f(a, lda, k, upper, 0, trans, row, row);
                sum /= diag_val;
            }

            rhs[row] = sum;
        }
    } else {
        for (int row = 0; row < n; ++row) {
            float_complex sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                float_complex a_val = op_triangular_banded_entry_f(a, lda, k, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                float_complex diag_val = op_triangular_banded_entry_f(a, lda, k, upper, 0, trans, row, row);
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
BLAS_L2_KERNEL void ctbsv_(char *uplo, char *trans, char *diag, int *n, int *k, float_complex *a, int *lda,
                           float_complex *x, int *incx) {
    if (!uplo || !trans || !diag || !n || !k || !a || !lda || !x || !incx) {
        return;
    }
    ctbsv_ref(*uplo, *trans, *diag, *n, *k, a, *lda, x, *incx);
}

