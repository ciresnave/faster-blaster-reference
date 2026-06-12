#ifndef SCALAPACK_PTRMM_FN
#error SCALAPACK_PTRMM_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRMM_LABEL
#error SCALAPACK_PTRMM_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRMM_TYPE
#error SCALAPACK_PTRMM_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PVALUE
#error SCALAPACK_PVALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PTRMM_ASSERT_EQ
#error SCALAPACK_PTRMM_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PTRMM_TYPE ptrmm_triangular_dense_entry(int upper, int unit_diag, int row, int col,
                                                         const SCALAPACK_PTRMM_TYPE *a, int lda) {
    if (row == col) {
        return unit_diag ? SCALAPACK_PVALUE(1.0, 0.0) : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : SCALAPACK_PVALUE(0.0, 0.0);
    }

    return (row > col) ? a[row + (col * lda)] : SCALAPACK_PVALUE(0.0, 0.0);
}

static void ptrmm_assert_matrix_close(const SCALAPACK_PTRMM_TYPE *actual, const SCALAPACK_PTRMM_TYPE *expected, int m,
                                      int n, int lda, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            SCALAPACK_PTRMM_ASSERT_EQ(actual[row + (col * lda)], expected[row + (col * m)], label);
        }
    }
}

static void ptrmm_apply_expected(char side, char uplo, char transa, char diag, int m, int n,
                                 SCALAPACK_PTRMM_TYPE alpha, const SCALAPACK_PTRMM_TYPE *a, int lda,
                                 const SCALAPACK_PTRMM_TYPE *b, int ldb, SCALAPACK_PTRMM_TYPE *out) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            SCALAPACK_PTRMM_TYPE sum = SCALAPACK_PVALUE(0.0, 0.0);

            if (left) {
                for (int k = 0; k < m; ++k) {
                    SCALAPACK_PTRMM_TYPE a_val = (transa == 'N' || transa == 'n')
                                                     ? ptrmm_triangular_dense_entry(upper, unit_diag, row, k, a, lda)
                                                     : ptrmm_triangular_dense_entry(upper, unit_diag, k, row, a, lda);
                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    SCALAPACK_PTRMM_TYPE a_val = (transa == 'N' || transa == 'n')
                                                     ? ptrmm_triangular_dense_entry(upper, unit_diag, k, col, a, lda)
                                                     : ptrmm_triangular_dense_entry(upper, unit_diag, col, k, a, lda);
                    sum += b[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }
}

static void test_alpha_zero_clears_output(void) {
    TEST_SUITE(SCALAPACK_PTRMM_LABEL " basic");
    TEST_CASE(SCALAPACK_PTRMM_LABEL ": alpha zero clears the output matrix");

    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int m = 2;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        SCALAPACK_PTRMM_TYPE alpha = SCALAPACK_PVALUE(0.0, 0.0);
        SCALAPACK_PTRMM_TYPE a[4] = {
            SCALAPACK_PVALUE(7.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(-1.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMM_TYPE b[4] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
        };
        SCALAPACK_PTRMM_TYPE expected[4] = {
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
        };

        SCALAPACK_PTRMM_FN(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ptrmm_assert_matrix_close(b, expected, 2, 2, 2, SCALAPACK_PTRMM_LABEL " alpha zero");
    }
}

static void test_left_unit_diagonal_ignores_stored_diagonal_and_offsets(void) {
    TEST_CASE(SCALAPACK_PTRMM_LABEL ": left unit diagonal ignores stored diagonal and offsets");

    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'N';
        char diag = 'U';
        int m = 3;
        int n = 2;
        int ia = 42;
        int ja = 24;
        int ib = 17;
        int jb = 19;
        int desca[9] = {91, 92, 93, 94, 95, 96, 97, 98, 99};
        int descb[9] = {81, 82, 83, 84, 85, 86, 87, 88, 89};
        SCALAPACK_PTRMM_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PTRMM_TYPE a[9] = {
            SCALAPACK_PVALUE(9.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(7.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(-0.5, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMM_TYPE b[6] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(-0.25, 0.0),
            SCALAPACK_PVALUE(0.5, 0.0),
            SCALAPACK_PVALUE(-1.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMM_TYPE original[6];
        SCALAPACK_PTRMM_TYPE expected[6];

        memcpy(original, b, sizeof(b));
        SCALAPACK_PTRMM_FN(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ptrmm_apply_expected(side, uplo, trans, diag, m, n, alpha, a, m, original, m, expected);
        ptrmm_assert_matrix_close(b, expected, 3, 2, 3, SCALAPACK_PTRMM_LABEL " left unit diag");
    }
}

static void test_left_transpose_matches_explicit_multiply(void) {
    TEST_CASE(SCALAPACK_PTRMM_LABEL ": left transpose matches explicit triangular multiply");

    {
        char side = 'L';
        char uplo = 'U';
        char trans = 'T';
        char diag = 'N';
        int m = 3;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        SCALAPACK_PTRMM_TYPE alpha = SCALAPACK_PVALUE(1.0, 0.0);
        SCALAPACK_PTRMM_TYPE a[9] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(4.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(-0.75, 0.0),
            SCALAPACK_PVALUE(5.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMM_TYPE b[6] = {
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(-1.0, 0.0),
            SCALAPACK_PVALUE(0.5, 0.0),
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(1.5, 0.0),
            SCALAPACK_PVALUE(-0.5, 0.0),
        };
        SCALAPACK_PTRMM_TYPE original[6];
        SCALAPACK_PTRMM_TYPE expected[6];

        memcpy(original, b, sizeof(b));
        SCALAPACK_PTRMM_FN(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ptrmm_apply_expected(side, uplo, trans, diag, m, n, alpha, a, m, original, m, expected);
        ptrmm_assert_matrix_close(b, expected, 3, 2, 3, SCALAPACK_PTRMM_LABEL " left transpose");
    }
}

static void test_right_lower_matches_explicit_multiply(void) {
    TEST_CASE(SCALAPACK_PTRMM_LABEL ": right lower matches explicit triangular multiply");

    {
        char side = 'R';
        char uplo = 'L';
        char trans = 'N';
        char diag = 'N';
        int m = 3;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        SCALAPACK_PTRMM_TYPE alpha = SCALAPACK_PVALUE(0.5, 0.0);
        SCALAPACK_PTRMM_TYPE a[4] = {
            SCALAPACK_PVALUE(2.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(0.0, 0.0),
            SCALAPACK_PVALUE(3.0, 0.0),
        };
        SCALAPACK_PTRMM_TYPE b[6] = {
            SCALAPACK_PVALUE(3.0, 0.0),
            SCALAPACK_PVALUE(-2.0, 0.0),
            SCALAPACK_PVALUE(1.0, 0.0),
            SCALAPACK_PVALUE(0.25, 0.0),
            SCALAPACK_PVALUE(2.5, 0.0),
            SCALAPACK_PVALUE(-0.75, 0.0),
        };
        SCALAPACK_PTRMM_TYPE original[6];
        SCALAPACK_PTRMM_TYPE expected[6];

        memcpy(original, b, sizeof(b));
        SCALAPACK_PTRMM_FN(&side, &uplo, &trans, &diag, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb);
        ptrmm_apply_expected(side, uplo, trans, diag, m, n, alpha, a, n, original, m, expected);
        ptrmm_assert_matrix_close(b, expected, 3, 2, 3, SCALAPACK_PTRMM_LABEL " right lower");
    }
}

int main(void) {
    reset_test_stats();
    test_alpha_zero_clears_output();
    test_left_unit_diagonal_ignores_stored_diagonal_and_offsets();
    test_left_transpose_matches_explicit_multiply();
    test_right_lower_matches_explicit_multiply();
    print_test_summary(SCALAPACK_PTRMM_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
