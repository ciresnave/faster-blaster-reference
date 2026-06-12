#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

static int syr2k_complex_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'T' || trans == 't';
}

static int syr2k_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

/**
 * @file zsyr2k.c
 * @brief ZSYR2K - double_complex Symmetric Rank-2K Update
 * C := alpha*A*B**T + alpha*B*A**T + beta*C
 * or C := alpha*A**T*B + alpha*B**T*A + beta*C
 */

static double_complex syr2k_term1_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static double_complex syr2k_term2_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

BLAS_L3_KERNEL void zsyr2k_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                               int lda, const double_complex *b, int ldb, double_complex beta, double_complex *c,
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

    if (alpha == cset(0.0, 0.0) && beta == cset(1.0, 0.0)) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    is_trans = (trans == 'T' || trans == 't');
    do_multiply = (alpha != cset(0.0, 0.0) && k > 0);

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
            double_complex sum = cset(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += syr2k_term1_d(a, lda, b, ldb, trans, row, col, index);
                sum += syr2k_term2_d(a, lda, b, ldb, trans, row, col, index);
            }

            c[row + (col * ldc)] = (alpha * sum) + (beta * c[row + (col * ldc)]);
        }
    }
}
