#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

#include <stdint.h>
#include <stdlib.h>

/*
 * @file ztrmm.c
 * @brief ZTRMM - Complex double triangular matrix-matrix multiply
 *
 * Computes B := alpha * op(A) * B or B := alpha * B * op(A),
 * where op(A) is A, A^T, or A^H.
 */

static double_complex triangular_dense_entry_d(const double_complex *a, int lda, int upper, int unit_diag, int row,
                                               int col) {
    if (row == col) {
        return unit_diag ? (double_complex)1.0 : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : (double_complex)0.0;
    }

    return (row > col) ? a[row + (col * lda)] : (double_complex)0.0;
}

static double_complex op_triangular_dense_entry_d(const double_complex *a, int lda, int upper, int unit_diag,
                                                  char transa, int row, int col) {
    double_complex value;

    if (transa == 'N' || transa == 'n') {
        return triangular_dense_entry_d(a, lda, upper, unit_diag, row, col);
    }

    value = triangular_dense_entry_d(a, lda, upper, unit_diag, col, row);
    if (transa == 'C' || transa == 'c') {
        value = __builtin_conj(value);
    }

    return value;
}

BLAS_L3_KERNEL void ztrmm_ref(char side, char uplo, char transa, char diag, int m, int n, double_complex alpha,
                              double_complex *a, int lda, double_complex *b, int ldb) {
    int left;
    int upper;
    int unit_diag;
    double_complex *out;

    if (!a || !b || m <= 0 || n <= 0) {
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    out = (double_complex *)malloc((size_t)m * (size_t)n * sizeof(*out));

    if (!out) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = (double_complex)0.0;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    double_complex a_val = op_triangular_dense_entry_d(a, lda, upper, unit_diag, transa, row, k);
                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    double_complex a_val = op_triangular_dense_entry_d(a, lda, upper, unit_diag, transa, k, col);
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
