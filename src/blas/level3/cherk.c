#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

/**
 * @file cherk.c
 * @brief CHERK - Complex Hermitian Rank-K Update
 * C := alpha*A*A**H + beta*C  or  C := alpha*A**H*A + beta*C
 */

static float_complex herk_product_f(const float_complex *a, int lda, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * __builtin_conjf(a[col + (index * lda)]);
    }

    return __builtin_conjf(a[index + (row * lda)]) * a[index + (col * lda)];
}

BLAS_L3_KERNEL void cherk_ref(char uplo, char trans, int n, int k, float alpha, const float_complex *A, int lda,
                              float beta, float_complex *C, int ldc) {
    int upper;

    if (!A || !C || n <= 0) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float_complex sum = (float_complex)0.0F;

            for (int index = 0; index < k; ++index) {
                sum += herk_product_f(A, lda, trans, row, col, index);
            }

            if (row == col) {
                float diagonal = (alpha * crealf(sum)) + (beta * crealf(C[row + (col * ldc)]));
                C[row + (col * ldc)] = (float_complex)diagonal;
            } else {
                C[row + (col * ldc)] = (alpha * sum) + (beta * C[row + (col * ldc)]);
            }
        }
    }
}
