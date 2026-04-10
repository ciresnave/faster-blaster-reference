/**
 * @file ctpsv.c
 * @brief Reference implementation of CTPSV (Complex single precision packed triangular solve)
 *
 * CTPSV: x := op(A)^(-1) * x where A is triangular packed and op(A) is A, A^T, or A^H.
 */

#include <blas_reference.h>
#include <stdlib.h>

static float_complex triangular_packed_entry_f(const float_complex *ap, int n, int upper, int unit_diag, int row,
                                               int col) {
    if (row == col) {
        if (unit_diag) {
            return csetf(1.0F, 0.0F);
        }

        if (upper) {
            return ap[((col * (col + 1)) / 2) + row];
        }

        return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
    }

    if (upper) {
        if (row < col) {
            return ap[((col * (col + 1)) / 2) + row];
        }
    } else {
        if (row > col) {
            return ap[(col * n) - ((col * (col - 1)) / 2) + (row - col)];
        }
    }

    return csetf(0.0F, 0.0F);
}

static float_complex op_triangular_packed_entry_f(const float_complex *ap, int n, int upper, int unit_diag, char trans,
                                                  int row, int col) {
    float_complex value;

    if (trans == 'N' || trans == 'n') {
        return triangular_packed_entry_f(ap, n, upper, unit_diag, row, col);
    }

    value = triangular_packed_entry_f(ap, n, upper, unit_diag, col, row);
    if (trans == 'C' || trans == 'c') {
        value = conjf(value);
    }

    return value;
}

BLAS_L2_KERNEL void ctpsv_ref(char uplo, char trans, char diag, int n, const float_complex *ap, float_complex *x,
                              int incx) {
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
                float_complex a_val = op_triangular_packed_entry_f(ap, n, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                float_complex diag_val = op_triangular_packed_entry_f(ap, n, upper, 0, trans, row, row);
                sum /= diag_val;
            }

            rhs[row] = sum;
        }
    } else {
        for (int row = 0; row < n; ++row) {
            float_complex sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                float_complex a_val = op_triangular_packed_entry_f(ap, n, upper, unit_diag, trans, row, col);
                sum -= a_val * rhs[col];
            }

            if (!unit_diag) {
                float_complex diag_val = op_triangular_packed_entry_f(ap, n, upper, 0, trans, row, row);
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
BLAS_L2_KERNEL void ctpsv_(char *uplo, char *trans, char *diag, int *n, float_complex *ap, float_complex *x,
                           int *incx) {
    if (!uplo || !trans || !diag || !n || !ap || !x || !incx) {
        return;
    }
    ctpsv_ref(*uplo, *trans, *diag, *n, ap, x, *incx);
}

