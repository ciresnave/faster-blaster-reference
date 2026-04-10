/**
 * @file dtrmm.c
 * @brief Reference implementation of DTRMM (Double precision triangular matrix multiply)
 *
 * DTRMM: B := alpha*A*B (double precision)
 */

#include <blas_reference.h>

#include <stdlib.h>

static double triangular_dense_entry_d(const double *a, int lda, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        return unit_diag ? 1.0 : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : 0.0;
    }

    return (row > col) ? a[row + (col * lda)] : 0.0;
}

static double op_triangular_dense_entry_d(const double *a, int lda, int upper, int unit_diag, char transa, int row,
                                          int col) {
    if (transa == 'N' || transa == 'n') {
        return triangular_dense_entry_d(a, lda, upper, unit_diag, row, col);
    }

    return triangular_dense_entry_d(a, lda, upper, unit_diag, col, row);
}

/**
 * Double precision triangular matrix multiply
 */
BLAS_L3_KERNEL
void dtrmm_ref(char side, char uplo, char trans, char diag, int m, int n, double alpha,
               const double *A, int lda, double *B, int ldb) {
    int left;
    int upper;
    int unit_diag;
    double *out;

    if (!A || !B || m <= 0 || n <= 0) {
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    unit_diag = (diag == 'U' || diag == 'u');
    out = (double *)malloc((size_t)m * (size_t)n * sizeof(*out));

    if (!out) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    double a_val = op_triangular_dense_entry_d(A, lda, upper, unit_diag, trans, row, k);
                    sum += a_val * B[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    double a_val = op_triangular_dense_entry_d(A, lda, upper, unit_diag, trans, k, col);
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

