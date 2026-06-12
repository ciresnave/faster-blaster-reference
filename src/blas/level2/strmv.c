/**
 * @file strmv.c
 * @brief Reference implementation of STRMV (Single precision triangular matrix-vector multiply)
 *
 * STRMV: x := A*x (or A^T*x) where A is triangular
 *
 * Similar to TRSV but does multiplication instead of solving
 */

#include <blas_reference.h>

static float strmv_triangular_entry(const float *a, int lda, int is_lower, int is_unit, int row, int col) {
    if (row == col) {
        return is_unit ? 1.0F : a[row + (col * lda)];
    }

    if (is_lower) {
        return (row > col) ? a[row + (col * lda)] : 0.0F;
    }

    return (row < col) ? a[row + (col * lda)] : 0.0F;
}

/**
 * Single precision triangular matrix-vector multiply
 *
 * @param uplo 'U'/'L' - upper or lower triangular
 * @param trans 'N'/'T'/'C' - no transpose, transpose, conjugate transpose
 * @param diag 'U'/'N' - unit diagonal or non-unit
 * @param n Dimension of A
 * @param A Triangular matrix (n x n, column-major)
 * @param lda Leading dimension of A
 * @param x Vector x (in-out)
 * @param incx Stride for x
 */
BLAS_L2_KERNEL
void strmv_ref(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx) {
    int is_unit;
    int is_lower;
    int is_notrans;
    int x_start;

    if (n <= 0 || incx == 0) {
        return;
    }

    float temp[n];

    is_unit = (diag == 'U' || diag == 'u');
    is_lower = (uplo == 'L' || uplo == 'l');
    is_notrans = (trans == 'N' || trans == 'n');
    x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        float sum = 0.0F;

        for (int col = 0; col < n; ++col) {
            float a_val;

            if (is_notrans) {
                a_val = strmv_triangular_entry(a, lda, is_lower, is_unit, row, col);
            } else {
                int trans_row = col;
                int trans_col = row;
                a_val = strmv_triangular_entry(a, lda, is_lower, is_unit, trans_row, trans_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }
        temp[row] = sum;
    }

    for (int i = 0; i < n; i++) {
        x[x_start + (i * incx)] = temp[i];
    }
}
