/**
 * @file dtrmv.c
 * @brief Reference implementation of DTRMV (Double precision triangular matrix-vector multiply)
 *
 * DTRMV: x := A*x (double precision)
 */

#include <blas_reference.h>

static double dtrmv_triangular_entry(const double *a, int lda, int is_lower, int is_unit, int row, int col) {
    if (row == col) {
        return is_unit ? 1.0 : a[row + (col * lda)];
    }

    if (is_lower) {
        return (row > col) ? a[row + (col * lda)] : 0.0;
    }

    return (row < col) ? a[row + (col * lda)] : 0.0;
}

/**
 * Double precision triangular matrix-vector multiply
 */
BLAS_L2_KERNEL
void dtrmv_ref(char uplo, char trans, char diag, int n, const double *a, int lda, double *x, int incx) {
    int is_unit;
    int is_lower;
    int is_notrans;
    int x_start;

    if (n <= 0 || incx == 0) {
        return;
    }

    double temp[n];

    is_unit = (diag == 'U' || diag == 'u');
    is_lower = (uplo == 'L' || uplo == 'l');
    is_notrans = (trans == 'N' || trans == 'n');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;

        for (int col = 0; col < n; ++col) {
            double a_val;

            if (is_notrans) {
                a_val = dtrmv_triangular_entry(a, lda, is_lower, is_unit, row, col);
            } else {
                int trans_row = col;
                int trans_col = row;
                a_val = dtrmv_triangular_entry(a, lda, is_lower, is_unit, trans_row, trans_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }
        temp[row] = sum;
    }

    for (int i = 0; i < n; i++) {
        x[x_start + (i * incx)] = temp[i];
    }
}
