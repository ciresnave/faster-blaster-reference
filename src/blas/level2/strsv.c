/**
 * @file strsv.c
 * @brief Reference implementation of STRSV (Single precision triangular solve)
 *
 * STRSV: x := A^(-1)*x (or A^T*x = b for triangular A)
 *
 * Solves the triangular system A*x = b where A is triangular
 * Uses forward/backward substitution
 */

#include <blas_reference.h>

static float strsv_triangular_entry(const float *a, int lda, int is_lower, int is_unit, int row, int col) {
    if (row == col) {
        return is_unit ? 1.0F : a[row + (col * lda)];
    }

    if (is_lower) {
        return (row > col) ? a[row + (col * lda)] : 0.0F;
    }

    return (row < col) ? a[row + (col * lda)] : 0.0F;
}

static float strsv_operator_entry(const float *a, int lda, int is_lower, int is_unit, int transpose, int row, int col) {
    if (transpose) {
        int source_row = col;
        int source_col = row;

        return strsv_triangular_entry(a, lda, is_lower, is_unit, source_row, source_col);
    }

    return strsv_triangular_entry(a, lda, is_lower, is_unit, row, col);
}

/**
 * Single precision triangular solve
 *
 * @param uplo 'U'/'L' - upper or lower triangular
 * @param trans 'N'/'T'/'C' - no transpose, transpose, conjugate transpose
 * @param diag 'U'/'N' - unit diagonal or non-unit
 * @param n Dimension of A
 * @param A Triangular matrix (n x n, column-major)
 * @param lda Leading dimension of A
 * @param x Vector x (will be overwritten with solution)
 * @param incx Stride for x
 */
BLAS_L2_KERNEL
void strsv_ref(char uplo, char trans, char diag, int n, const float *a, int lda, float *x, int incx) {
    int is_unit;
    int is_lower;
    int transpose;
    int op_is_lower;
    int x_start;

    if (n <= 0 || incx == 0) {
        return;
    }

    float rhs[n];
    float solution[n];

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
            float sum = rhs[row];

            for (int col = 0; col < row; ++col) {
                sum -= strsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, col) * solution[col];
            }

            if (!is_unit) {
                float diagonal = strsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, row);

                if (diagonal == 0.0F) {
                    diagonal = 1.0F;
                }
                sum /= diagonal;
            }

            solution[row] = sum;
        }
    } else {
        for (int row = n - 1; row >= 0; --row) {
            float sum = rhs[row];

            for (int col = row + 1; col < n; ++col) {
                sum -= strsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, col) * solution[col];
            }

            if (!is_unit) {
                float diagonal = strsv_operator_entry(a, lda, is_lower, is_unit, transpose, row, row);

                if (diagonal == 0.0F) {
                    diagonal = 1.0F;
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
