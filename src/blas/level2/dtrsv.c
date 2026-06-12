/**
 * @file dtrsv.c
 * @brief Reference implementation of DTRSV (Double precision triangular solve)
 *
 * DTRSV: x := A^(-1)*x (double precision)
 */

#include <blas_reference.h>

static double dtrsv_triangular_entry(const double *a, int lda, int is_lower, int is_unit, int row, int col) {
    if (row == col) {
        return is_unit ? 1.0 : a[row + (col * lda)];
    }

    if (is_lower) {
        return (row > col) ? a[row + (col * lda)] : 0.0;
    }

    return (row < col) ? a[row + (col * lda)] : 0.0;
}

static double dtrsv_operator_entry(const double *a, int lda, int is_lower, int is_unit, int transpose, int row,
                                   int col) {
    if (transpose) {
        int source_row = col;
        int source_col = row;

        return dtrsv_triangular_entry(a, lda, is_lower, is_unit, source_row, source_col);
    }

    return dtrsv_triangular_entry(a, lda, is_lower, is_unit, row, col);
}

/**
 * Double precision triangular solve
 */
BLAS_L2_KERNEL
void dtrsv_ref(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx) {
    int is_unit;
    int is_lower;
    int transpose;
    int op_is_lower;
    int x_start;

    if (n <= 0 || incx == 0) {
        return;
    }

    double rhs[n];
    double solution[n];

    is_unit = (diag == 'U' || diag == 'u');
    is_lower = (uplo == 'L' || uplo == 'l');
    transpose = !(trans == 'N' || trans == 'n');
    op_is_lower = transpose ? !is_lower : is_lower;
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        rhs[i] = x[x_start + (i * incx)];
    }

    if (op_is_lower) {
        for (int row = 0; row < n; ++row) {
            double sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                sum -= dtrsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, col) * solution[col];
            }

            if (!is_unit) {
                double diagonal = dtrsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, row);

                if (diagonal == 0.0) {
                    diagonal = 1.0;
                }
                sum /= diagonal;
            }

            solution[row] = sum;
        }
    } else {
        for (int row = n - 1; row >= 0; --row) {
            double sum = rhs[row];

            for (int col = row + 1; col < n; ++col) {
                sum -= dtrsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, col) * solution[col];
            }

            if (!is_unit) {
                double diagonal = dtrsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, row);

                if (diagonal == 0.0) {
                    diagonal = 1.0;
                }
                sum /= diagonal;
            }

            solution[row] = sum;
        }
    }

    for (int i = 0; i < n; ++i) {
        x[x_start + (i * incx)] = solution[i];
    }
}
