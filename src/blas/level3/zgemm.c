#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/**
 * @file zgemm.c
 * @brief ZGEMM - Complex General Matrix-Matrix Multiply
 * C := alpha*op(A)*op(B) + beta*C
 */

static int gemm_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static double_complex gemm_entry_d(const double_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return __builtin_conj(matrix[col + (row * ld)]);
}

static void gemm_scale_c_d(int m, int n, double_complex beta, double_complex *c, int ldc) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            c[row + (col * ldc)] *= beta;
        }
    }
}

BLAS_L3_KERNEL void zgemm_ref(char trans_a, char trans_b, int m, int n, int k, double_complex alpha,
                              const double_complex *a, int lda, const double_complex *b, int ldb, double_complex beta,
                              double_complex *c, int ldc) {
    if (m <= 0 || n <= 0 || !c) {
        return;
    }

    if (!gemm_trans_valid(trans_a) || !gemm_trans_valid(trans_b) || ldc < m) {
        return;
    }

    if (alpha == cset(0.0, 0.0) && beta == cset(1.0, 0.0)) {
        return;
    }

    if (beta == cset(0.0, 0.0)) {
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                c[row + (col * ldc)] = cset(0.0, 0.0);
            }
        }
    } else if (beta != cset(1.0, 0.0)) {
        gemm_scale_c_d(m, n, beta, c, ldc);
    }

    if (k <= 0 || alpha == cset(0.0, 0.0)) {
        return;
    }

    if (!a || !b || lda < ((trans_a == 'N' || trans_a == 'n') ? m : k) ||
        ldb < ((trans_b == 'N' || trans_b == 'n') ? k : n)) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = cset(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_d(a, lda, trans_a, row, index) * gemm_entry_d(b, ldb, trans_b, index, col);
            }

            c[row + (col * ldc)] += alpha * sum;
        }
    }
}
