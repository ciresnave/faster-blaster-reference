/**
 * @file strmm.c
 * @brief Reference implementation of STRMM (Single precision triangular matrix multiply)
 *
 * STRMM: B := alpha*A*B (or B := alpha*B*A) where A is triangular
 */

#include <blas_reference.h>

#include <stdlib.h>

static float triangular_dense_entry_f(const float *a, int lda, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        return unit_diag ? 1.0F : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : 0.0F;
    }

    return (row > col) ? a[row + (col * lda)] : 0.0F;
}

static float op_triangular_dense_entry_f(const float *a, int lda, int upper, int unit_diag, char transa, int row,
                                         int col) {
    if (transa == 'N' || transa == 'n') {
        return triangular_dense_entry_f(a, lda, upper, unit_diag, row, col);
    }

    return triangular_dense_entry_f(a, lda, upper, unit_diag, col, row);
}

/**
 * Single precision triangular matrix multiply
 *
 * @param side 'L'/'R' - A on left or right
 * @param uplo 'U'/'L' - upper or lower triangle
 * @param trans 'N'/'T'/'C' - no transpose, transpose, conjugate transpose
 * @param diag 'U'/'N' - unit diagonal or non-unit
 * @param m Number of rows in B
 * @param n Number of columns in B
 * @param alpha Scalar
 * @param A Triangular matrix (m x m or n x n)
 * @param lda Leading dimension
 * @param B Matrix B (m x n, in-out)
 * @param ldb Leading dimension
 */
BLAS_L3_KERNEL
void strmm_ref(char side, char uplo, char trans, char diag, int m, int n, float alpha,
               const float *A, int lda, float *B, int ldb) {
    int left;
    int upper;
    int unit_diag;
    float *out;

    if (!A || !B || m <= 0 || n <= 0) {
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    out = (float *)malloc((size_t)m * (size_t)n * sizeof(*out));

    if (!out) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    float a_val = op_triangular_dense_entry_f(A, lda, upper, unit_diag, trans, row, k);
                    sum += a_val * B[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    float a_val = op_triangular_dense_entry_f(A, lda, upper, unit_diag, trans, k, col);
                    sum += B[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            B[row + (col * ldb)] = out[row + (col * m)];
        }
    }

    free(out);
}

