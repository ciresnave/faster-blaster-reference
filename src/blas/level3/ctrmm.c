#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

#include <stdint.h>
#include <stdlib.h>

/*
 * @file ctrmm.c
 * @brief CTRMM - Complex triangular matrix-matrix multiply
 *
 * Computes B := alpha * op(A) * B or B := alpha * B * op(A),
 * where op(A) is A, A^T, or A^H.
 */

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

static float_complex op_triangular_dense_entry_f(const float_complex *a, int lda, int upper, int unit_diag, char transa,
                                                 int row, int col) {
    float_complex value;

    if (transa == 'N' || transa == 'n') {
        return triangular_dense_entry_f(a, lda, upper, unit_diag, row, col);
    }

    value = triangular_dense_entry_f(a, lda, upper, unit_diag, col, row);
    if (transa == 'C' || transa == 'c') {
        value = __builtin_conjf(value);
    }

    return value;
}

BLAS_L3_KERNEL void ctrmm_ref(char side, char uplo, char transa, char diag, int m, int n, float_complex alpha,
                              float_complex *a, int lda, float_complex *b, int ldb) {
    int left;
    int upper;
    int unit_diag;
    float_complex *out;

    if (!a || !b || m <= 0 || n <= 0) {
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    out = (float_complex *)malloc((size_t)m * (size_t)n * sizeof(*out));

    if (!out) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float_complex sum = (float_complex)0.0F;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, transa, row, k);
                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    float_complex a_val = op_triangular_dense_entry_f(a, lda, upper, unit_diag, transa, k, col);
                    sum += b[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            b[row + (col * ldb)] = out[row + (col * m)];
        }
    }

    free(out);
}
