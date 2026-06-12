#include "../../../include/blas_attributes.h"
#include "blas_complex.h"

static int hemm_side_valid(char side) {
    return side == 'L' || side == 'l' || side == 'R' || side == 'r';
}

static int hemm_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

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
    int do_multiply;

    if (!C || m <= 0 || n <= 0) {
        return;
    }

    if (!hemm_side_valid(side) || !hemm_uplo_valid(uplo) || ldc < m) {
        return;
    }

    left = (side == 'L' || side == 'l');
    upper = (uplo == 'U' || uplo == 'u');
    do_multiply = (alpha != cset(0.0, 0.0));

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            C[row + (col * ldc)] = beta * C[row + (col * ldc)];
        }
    }

    if (!do_multiply) {
        return;
    }

    if (!A || !B || lda < (left ? m : n) || ldb < m) {
        return;
    }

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

            C[row + (col * ldc)] += alpha * sum;
        }
    }
}
