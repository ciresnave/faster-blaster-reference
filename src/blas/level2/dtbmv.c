/**
 * @file dtbmv.c
 * @brief Reference implementation of DTBMV (Double precision triangular banded)
 */

#include <blas_reference.h>

static double dtbmv_triangular_banded_entry(const double *a, int lda, int k, int is_upper, int is_unit, int row,
                                            int col) {
    int column_offset = col * lda;

    if (row == col) {
        if (is_unit) {
            return 1.0;
        }

        return is_upper ? a[k + column_offset] : a[column_offset];
    }

    if (is_upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + column_offset];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + column_offset];
        }
    }

    return 0.0;
}

BLAS_L2_KERNEL
void dtbmv_ref(char uplo, char trans, char diag, int n, int k, const double *a, int lda, double *x, int incx) {
    int is_upper;
    int is_unit;
    int x_start;
    double x_copy[n];

    if (n <= 0 || k < 0 || lda < (k + 1) || incx == 0) {
        return;
    }

    is_upper = (uplo == 'U' || uplo == 'u');
    is_unit = (diag == 'U' || diag == 'u');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        x_copy[i] = x[x_start + (i * incx)];
    }

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;

        for (int col = 0; col < n; ++col) {
            double a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = dtbmv_triangular_banded_entry(a, lda, k, is_upper, is_unit, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = dtbmv_triangular_banded_entry(a, lda, k, is_upper, is_unit, source_row, source_col);
            }

            sum += a_val * x_copy[col];
        }

        x[x_start + (row * incx)] = sum;
    }
}
