#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

static int syr2k_complex_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't';
}

static int syr2k_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

/**
 * @file csyr2k.c
 * @brief CSYR2K - Complex Symmetric Rank-2K Update
 * C := alpha*A*B**T + alpha*B*A**T + beta*C
 * or C := alpha*A**T*B + alpha*B**T*A + beta*C
 */

static float_complex syr2k_term1_f(const float_complex *a, int lda, const float_complex *b, int ldb, char trans,
                                   int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static float_complex syr2k_term2_f(const float_complex *a, int lda, const float_complex *b, int ldb, char trans,
                                   int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

BLAS_L3_KERNEL void csyr2k_ref(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a,
                               int lda, const float_complex *b, int ldb, float_complex beta, float_complex *c,
                               int ldc) {
    int upper;
    int is_trans;
    int do_multiply;

    if (!c || n <= 0) {
        return;
    }

    if (!syr2k_uplo_valid(uplo) || !syr2k_complex_trans_valid(trans) || ldc < n) {
        return;
    }

    if (alpha == csetf(0.0F, 0.0F) && beta == csetf(1.0F, 0.0F)) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    is_trans = (trans == 'T' || trans == 't');
    do_multiply = (alpha != csetf(0.0F, 0.0F) && k > 0);

    if (!do_multiply) {
        for (int col = 0; col < n; ++col) {
            int row_start = upper ? 0 : col;
            int row_end = upper ? col : (n - 1);

            for (int row = row_start; row <= row_end; ++row) {
                c[row + (col * ldc)] = beta * c[row + (col * ldc)];
            }
        }
        return;
    }

    if (!a || !b || lda < (is_trans ? k : n) || ldb < (is_trans ? k : n)) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float_complex sum = csetf(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += syr2k_term1_f(a, lda, b, ldb, trans, row, col, index);
                sum += syr2k_term2_f(a, lda, b, ldb, trans, row, col, index);
            }

            c[row + (col * ldc)] = (alpha * sum) + (beta * c[row + (col * ldc)]);
        }
    }
}
