#include "../../../include/blas_attributes.h"
#include "../../../include/blas_complex.h"

static int her2k_trans_valid(char trans) {
    return trans == 'N' || trans == 'n' || trans == 'C' || trans == 'c';
}

static int her2k_uplo_valid(char uplo) {
    return uplo == 'U' || uplo == 'u' || uplo == 'L' || uplo == 'l';
}

/**
 * @file zher2k.c
 * @brief ZHER2K - double_complex Hermitian Rank-2K Update
 * C := alpha*A*B**H + conj(alpha)*B*A**H + beta*C
 * or C := alpha*A**H*B + conj(alpha)*B**H*A + beta*C
 */

static double_complex her2k_term1_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * __builtin_conj(b[col + (index * ldb)]);
    }

    return __builtin_conj(a[index + (row * lda)]) * b[index + (col * ldb)];
}

static double_complex her2k_term2_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * __builtin_conj(a[col + (index * lda)]);
    }

    return __builtin_conj(b[index + (row * ldb)]) * a[index + (col * lda)];
}

BLAS_L3_KERNEL void zher2k_ref(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *A,
                               int lda, const double_complex *B, int ldb, double beta, double_complex *C, int ldc) {
    int upper;
    int is_conj_trans;
    int do_multiply;
    double_complex alpha_conj;

    if (!C || n <= 0) {
        return;
    }

    if (!her2k_uplo_valid(uplo) || !her2k_trans_valid(trans) || ldc < n) {
        return;
    }

    upper = (uplo == 'U' || uplo == 'u');
    is_conj_trans = (trans == 'C' || trans == 'c');
    do_multiply = (alpha != (double_complex)0.0 && k > 0);
    alpha_conj = __builtin_conj(alpha);

    if (!do_multiply) {
        for (int col = 0; col < n; ++col) {
            int row_start = upper ? 0 : col;
            int row_end = upper ? col : (n - 1);

            for (int row = row_start; row <= row_end; ++row) {
                if (row == col) {
                    double diagonal = beta * creal(C[row + (col * ldc)]);
                    C[row + (col * ldc)] = (double_complex)diagonal;
                } else {
                    C[row + (col * ldc)] = beta * C[row + (col * ldc)];
                }
            }
        }
        return;
    }

    if (!A || !B || lda < (is_conj_trans ? k : n) || ldb < (is_conj_trans ? k : n)) {
        return;
    }

    for (int col = 0; col < n; ++col) {
        int row_start = upper ? 0 : col;
        int row_end = upper ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double_complex sum = (double_complex)0.0;

            for (int index = 0; index < k; ++index) {
                sum += (alpha * her2k_term1_d(A, lda, B, ldb, trans, row, col, index));
                sum += (alpha_conj * her2k_term2_d(A, lda, B, ldb, trans, row, col, index));
            }

            if (row == col) {
                double diagonal = creal(sum) + (beta * creal(C[row + (col * ldc)]));
                C[row + (col * ldc)] = (double_complex)diagonal;
            } else {
                C[row + (col * ldc)] = sum + (beta * C[row + (col * ldc)]);
            }
        }
    }
}
