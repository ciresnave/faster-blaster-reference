#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/**
 * @file cgemm.c
 * @brief CGEMM - Complex General Matrix-Matrix Multiply
 * C := alpha*op(A)*op(B) + beta*C
 */

static int gemm_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't' || trans == 'C' || trans == 'c';
}

static float_complex gemm_entry_f(const float_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return __builtin_conjf(matrix[col + (row * ld)]);
}

static void gemm_scale_c_f(int m, int n, float_complex beta, float_complex *c, int ldc) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            c[row + (col * ldc)] *= beta;
        }
    }
}

BLAS_L3_KERNEL void cgemm_ref(char trans_a, char trans_b, int m, int n, int k, float_complex alpha,
                              const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta,
                              float_complex *c, int ldc) {
    if (m <= 0 || n <= 0 || !c) {
        return;
    }

    if (!gemm_trans_valid(trans_a) || !gemm_trans_valid(trans_b) || ldc < m) {
        return;
    }

    if (alpha == csetf(0.0F, 0.0F) && beta == csetf(1.0F, 0.0F)) {
        return;
    }

    if (beta == csetf(0.0F, 0.0F)) {
        for (int col = 0; col < n; ++col) {
            for (int row = 0; row < m; ++row) {
                c[row + (col * ldc)] = csetf(0.0F, 0.0F);
            }
        }
    } else if (beta != csetf(1.0F, 0.0F)) {
        gemm_scale_c_f(m, n, beta, c, ldc);
    }

    if (k <= 0 || alpha == csetf(0.0F, 0.0F)) {
        return;
    }

    if (!a || !b || lda < ((trans_a == 'N' || trans_a == 'n') ? m : k) ||
        ldb < ((trans_b == 'N' || trans_b == 'n') ? k : n)) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float_complex sum = csetf(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, lda, trans_a, row, index) * gemm_entry_f(b, ldb, trans_b, index, col);
            }

            c[row + (col * ldc)] += alpha * sum;
        }
    }
}
