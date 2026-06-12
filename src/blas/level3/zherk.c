#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

static int herk_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'C' || trans == 'c';
}

static int herk_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

/**
 * @file zherk.c
 * @brief ZHERK - Complex double Hermitian Rank-K Update
 * C := alpha*A*A**H + beta*C  or  C := alpha*A**H*A + beta*C
 */

static double_complex herk_product_d(const double_complex *a, int lda, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * __builtin_conj(a[col + (index * lda)]);
    }

    return __builtin_conj(a[index + (row * lda)]) * a[index + (col * lda)];
}

BLAS_L3_KERNEL void zherk_ref(char uplo, char trans, int n, int k, double alpha, const double_complex *A, int lda,
                              double beta, double_complex *C, int ldc) {
    int upper;
    int is_conj_trans;

    if (!C || n <= 0) {
        return;
    }

    if (!herk_uplo_valid(uplo) || !herk_trans_valid(trans) || ldc < n) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    is_conj_trans = (trans == 'C' || trans == 'c');

    if (k > 0 && (!A || lda < (is_conj_trans ? k : n))) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double_complex sum = (double_complex)0.0;

            for (int index = 0; index < k; ++index) {
                sum += herk_product_d(A, lda, trans, row, col, index);
            }

            if (row == col) {
                double diagonal = (alpha * creal(sum)) + (beta * creal(C[row + (col * ldc)]));
                C[row + (col * ldc)] = (double_complex)diagonal;
            } else {
                C[row + (col * ldc)] = (alpha * sum) + (beta * C[row + (col * ldc)]);
            }
        }
    }
}
