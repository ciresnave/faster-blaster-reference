#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

static int syrk_complex_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't';
}

static int syrk_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

/**
 * @file zsyrk.c
 * @brief ZSYRK - double_complex Symmetric Rank-K Update
 * C := alpha*A*A**T + beta*C  or  C := alpha*A**T*A + beta*C
 */

static double_complex syrk_product_d(const double_complex *a, int lda, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * a[col + (index * lda)];
    }

    return a[index + (row * lda)] * a[index + (col * lda)];
}

BLAS_L3_KERNEL void zsyrk_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                              int lda, double_complex beta, double_complex *c, int ldc) {
    int upper;
    int is_trans;

    if (!c || n <= 0) {
        return;
    }

    if (!syrk_uplo_valid(uplo) || !syrk_complex_trans_valid(trans) || ldc < n) {
        return;
    }

    if (alpha == cset(0.0, 0.0) && beta == cset(1.0, 0.0)) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    is_trans = (trans == 'T' || trans == 't');

    if (k > 0 && (!a || lda < (is_trans ? k : n))) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double_complex sum = cset(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += syrk_product_d(a, lda, trans, row, col, index);
            }

            c[row + (col * ldc)] = (alpha * sum) + (beta * c[row + (col * ldc)]);
        }
    }
}
