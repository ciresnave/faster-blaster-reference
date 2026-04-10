#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

/*
 *
 * @file zhemm.c
 * @brief ZHEMM - double_complex Hermitian Matrix-Matrix
 * Multiply
 * C :=
 * alpha*A*B + beta*C or C := alpha*B*A + beta*C
 * where A is
 * hermitian */

static double_complex hermitian_entry_d(const double_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return (double_complex) __real__(a[row + (col * lda)]);
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : __builtin_conj(a[col + (row * lda)]);
    }

    return (row > col) ? a[row + (col * lda)] : __builtin_conj(a[col + (row * lda)]);
}

BLAS_L3_KERNEL void zhemm_ref(char side, char uplo, int m, int n, double_complex alpha, const double_complex *A,
                              int lda, const double_complex *B, int ldb, double_complex beta, double_complex *C,
                              int ldc) {
    int left;
    int upper;

    if (!A || !B || !C || m <= 0 || n <= 0) {
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = (double_complex)0.0;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    sum += hermitian_entry_d(A, lda, upper, row, k) * B[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    sum += B[row + (k * ldb)] * hermitian_entry_d(A, lda, upper, k, col);
                }
            }

            C[row + (col * ldc)] = (alpha * sum) + (beta * C[row + (col * ldc)]);
        }
    }
}
