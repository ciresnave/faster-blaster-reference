#ifndef SCALAPACK_PSYMM_FN
#error SCALAPACK_PSYMM_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMM_LABEL
#error SCALAPACK_PSYMM_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMM_TYPE
#error SCALAPACK_PSYMM_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMM_VALUE
#error SCALAPACK_PSYMM_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYMM_ASSERT_EQ
#error SCALAPACK_PSYMM_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PSYMM_TYPE psymm_symmetric_entry(const SCALAPACK_PSYMM_TYPE *a, int lda, int upper, int row,
                                                  int col) {
    if (row == col) {
        return a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row > col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void psymm_assert_matrix_close(const SCALAPACK_PSYMM_TYPE *actual, const SCALAPACK_PSYMM_TYPE *expected, int m,
                                      int n, int ldc, const char *label_prefix) {
    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < m; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s C[%d,%d]", label_prefix, row, column);
            SCALAPACK_PSYMM_ASSERT_EQ(actual[row + (column * ldc)], expected[row + (column * m)], label);
        }
    }
}

static void psymm_expected(char side, char uplo, int m, int n, SCALAPACK_PSYMM_TYPE alpha,
                           const SCALAPACK_PSYMM_TYPE *a, int lda, const SCALAPACK_PSYMM_TYPE *b, int ldb,
                           SCALAPACK_PSYMM_TYPE beta, const SCALAPACK_PSYMM_TYPE *c_in, int ldc,
                           SCALAPACK_PSYMM_TYPE *expected) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int column = 0; column < n; ++column) {
        for (int row = 0; row < m; ++row) {
            SCALAPACK_PSYMM_TYPE sum = SCALAPACK_PSYMM_VALUE(0.0, 0.0);

            if (left) {
                for (int index = 0; index < m; ++index) {
                    sum += psymm_symmetric_entry(a, lda, upper, row, index) * b[index + (column * ldb)];
                }
            } else {
                for (int index = 0; index < n; ++index) {
                    sum += b[row + (index * ldb)] * psymm_symmetric_entry(a, lda, upper, index, column);
                }
            }

            expected[row + (column * m)] = (alpha * sum) + (beta * c_in[row + (column * ldc)]);
        }
    }
}

static void test_left_upper_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYMM_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYMM_LABEL ": left upper ignores offsets and descriptors");

    {
        char side = 'L';
        char uplo = 'U';
        int m = 3;
        int n = 2;
        int ia = 17;
        int ja = 19;
        int ib = 23;
        int jb = 29;
        int ic = 31;
        int jc = 37;
        int desca[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int descb[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        int descc[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        SCALAPACK_PSYMM_TYPE alpha = SCALAPACK_PSYMM_VALUE(1.25, -0.5);
        SCALAPACK_PSYMM_TYPE beta = SCALAPACK_PSYMM_VALUE(-0.75, 0.25);
        SCALAPACK_PSYMM_TYPE a[9] = {
            SCALAPACK_PSYMM_VALUE(6.0, 9.0),
            SCALAPACK_PSYMM_VALUE(50.0, -10.0),
            SCALAPACK_PSYMM_VALUE(-30.0, 20.0),
            SCALAPACK_PSYMM_VALUE(1.0, 2.0),
            SCALAPACK_PSYMM_VALUE(5.0, -7.0),
            SCALAPACK_PSYMM_VALUE(11.0, 8.0),
            SCALAPACK_PSYMM_VALUE(-0.5, 1.5),
            SCALAPACK_PSYMM_VALUE(2.0, -3.0),
            SCALAPACK_PSYMM_VALUE(4.0, 12.0),
        };
        SCALAPACK_PSYMM_TYPE b[6] = {
            SCALAPACK_PSYMM_VALUE(1.0, 0.5),
            SCALAPACK_PSYMM_VALUE(-2.0, 1.0),
            SCALAPACK_PSYMM_VALUE(0.75, -1.5),
            SCALAPACK_PSYMM_VALUE(3.0, -0.25),
            SCALAPACK_PSYMM_VALUE(-1.0, 2.0),
            SCALAPACK_PSYMM_VALUE(2.5, 1.5),
        };
        SCALAPACK_PSYMM_TYPE c[6] = {
            SCALAPACK_PSYMM_VALUE(0.5, 0.75),
            SCALAPACK_PSYMM_VALUE(-1.0, 2.0),
            SCALAPACK_PSYMM_VALUE(3.0, -1.0),
            SCALAPACK_PSYMM_VALUE(2.0, 0.25),
            SCALAPACK_PSYMM_VALUE(-0.5, -1.5),
            SCALAPACK_PSYMM_VALUE(1.5, 0.5),
        };
        SCALAPACK_PSYMM_TYPE c_in[6];
        SCALAPACK_PSYMM_TYPE expected[6];

        memcpy(c_in, c, sizeof(c));
        psymm_expected(side, uplo, m, n, alpha, a, m, b, m, beta, c_in, m, expected);

        SCALAPACK_PSYMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        psymm_assert_matrix_close(c, expected, m, n, m, SCALAPACK_PSYMM_LABEL " left upper");
    }
}

static void test_right_lower_uses_n_based_lda(void) {
    TEST_CASE(SCALAPACK_PSYMM_LABEL ": right lower uses n-based lda");

    {
        char side = 'R';
        char uplo = 'L';
        int m = 2;
        int n = 3;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PSYMM_TYPE alpha = SCALAPACK_PSYMM_VALUE(-0.5, 1.0);
        SCALAPACK_PSYMM_TYPE beta = SCALAPACK_PSYMM_VALUE(0.75, -0.25);
        SCALAPACK_PSYMM_TYPE a[9] = {
            SCALAPACK_PSYMM_VALUE(2.0, 4.0),
            SCALAPACK_PSYMM_VALUE(1.0, -2.0),
            SCALAPACK_PSYMM_VALUE(-0.5, 1.0),
            SCALAPACK_PSYMM_VALUE(40.0, 8.0),
            SCALAPACK_PSYMM_VALUE(3.0, 6.0),
            SCALAPACK_PSYMM_VALUE(2.5, -0.75),
            SCALAPACK_PSYMM_VALUE(-12.0, 7.0),
            SCALAPACK_PSYMM_VALUE(15.0, -9.0),
            SCALAPACK_PSYMM_VALUE(5.0, -3.0),
        };
        SCALAPACK_PSYMM_TYPE b[6] = {
            SCALAPACK_PSYMM_VALUE(1.0, -1.0),
            SCALAPACK_PSYMM_VALUE(0.25, 2.0),
            SCALAPACK_PSYMM_VALUE(-2.5, 1.5),
            SCALAPACK_PSYMM_VALUE(3.0, 0.5),
            SCALAPACK_PSYMM_VALUE(-1.0, -0.5),
            SCALAPACK_PSYMM_VALUE(0.75, 2.25),
        };
        SCALAPACK_PSYMM_TYPE c[6] = {
            SCALAPACK_PSYMM_VALUE(0.25, -0.75),
            SCALAPACK_PSYMM_VALUE(-1.5, 0.5),
            SCALAPACK_PSYMM_VALUE(2.0, 1.0),
            SCALAPACK_PSYMM_VALUE(-0.5, 1.5),
            SCALAPACK_PSYMM_VALUE(1.25, -2.0),
            SCALAPACK_PSYMM_VALUE(0.0, 0.5),
        };
        SCALAPACK_PSYMM_TYPE c_in[6];
        SCALAPACK_PSYMM_TYPE expected[6];

        memcpy(c_in, c, sizeof(c));
        psymm_expected(side, uplo, m, n, alpha, a, n, b, m, beta, c_in, m, expected);

        SCALAPACK_PSYMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        psymm_assert_matrix_close(c, expected, m, n, m, SCALAPACK_PSYMM_LABEL " right lower");
    }
}

static void test_alpha_zero_scales_c_by_beta(void) {
    TEST_CASE(SCALAPACK_PSYMM_LABEL ": alpha zero reduces to beta scaling of C");

    {
        char side = 'L';
        char uplo = 'U';
        int m = 2;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PSYMM_TYPE alpha = SCALAPACK_PSYMM_VALUE(0.0, 0.0);
        SCALAPACK_PSYMM_TYPE beta = SCALAPACK_PSYMM_VALUE(-0.5, 0.75);
        SCALAPACK_PSYMM_TYPE a[4] = {
            SCALAPACK_PSYMM_VALUE(4.0, 3.0),
            SCALAPACK_PSYMM_VALUE(0.0, 0.0),
            SCALAPACK_PSYMM_VALUE(2.0, -1.0),
            SCALAPACK_PSYMM_VALUE(5.0, 7.0),
        };
        SCALAPACK_PSYMM_TYPE b[4] = {
            SCALAPACK_PSYMM_VALUE(1.0, 1.0),
            SCALAPACK_PSYMM_VALUE(-2.0, 0.5),
            SCALAPACK_PSYMM_VALUE(0.5, -1.5),
            SCALAPACK_PSYMM_VALUE(3.0, 2.0),
        };
        SCALAPACK_PSYMM_TYPE c[4] = {
            SCALAPACK_PSYMM_VALUE(1.0, -2.0),
            SCALAPACK_PSYMM_VALUE(0.5, 3.0),
            SCALAPACK_PSYMM_VALUE(-1.5, 0.25),
            SCALAPACK_PSYMM_VALUE(2.0, -0.5),
        };
        SCALAPACK_PSYMM_TYPE expected[4];

        for (int index = 0; index < 4; ++index) {
            expected[index] = beta * c[index];
        }

        SCALAPACK_PSYMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        psymm_assert_matrix_close(c, expected, m, n, m, SCALAPACK_PSYMM_LABEL " alpha zero");
    }
}

static void test_zero_m_quick_return_leaves_c_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYMM_LABEL ": m = 0 quick return leaves C unchanged");

    {
        char side = 'R';
        char uplo = 'L';
        int m = 0;
        int n = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PSYMM_TYPE alpha = SCALAPACK_PSYMM_VALUE(1.0, 0.0);
        SCALAPACK_PSYMM_TYPE beta = SCALAPACK_PSYMM_VALUE(0.5, 0.0);
        SCALAPACK_PSYMM_TYPE a[4] = {
            SCALAPACK_PSYMM_VALUE(1.0, 2.0),
            SCALAPACK_PSYMM_VALUE(3.0, 4.0),
            SCALAPACK_PSYMM_VALUE(5.0, 6.0),
            SCALAPACK_PSYMM_VALUE(7.0, 8.0),
        };
        SCALAPACK_PSYMM_TYPE b[4] = {
            SCALAPACK_PSYMM_VALUE(-1.0, -2.0),
            SCALAPACK_PSYMM_VALUE(-3.0, -4.0),
            SCALAPACK_PSYMM_VALUE(-5.0, -6.0),
            SCALAPACK_PSYMM_VALUE(-7.0, -8.0),
        };
        SCALAPACK_PSYMM_TYPE c[4] = {
            SCALAPACK_PSYMM_VALUE(-1.0, 1.0),
            SCALAPACK_PSYMM_VALUE(2.0, -2.0),
            SCALAPACK_PSYMM_VALUE(3.0, -3.0),
            SCALAPACK_PSYMM_VALUE(4.0, -4.0),
        };
        SCALAPACK_PSYMM_TYPE expected[4];

        memcpy(expected, c, sizeof(c));

        SCALAPACK_PSYMM_FN(&side, &uplo, &m, &n, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic, &jc,
                           descc);

        for (int index = 0; index < 4; ++index) {
            char label[96];

            snprintf(label, sizeof(label), "%s quick return C[%d]", SCALAPACK_PSYMM_LABEL, index);
            SCALAPACK_PSYMM_ASSERT_EQ(c[index], expected[index], label);
        }
    }
}

int main(void) {
    reset_test_stats();
    test_left_upper_ignores_offsets();
    test_right_lower_uses_n_based_lda();
    test_alpha_zero_scales_c_by_beta();
    test_zero_m_quick_return_leaves_c_unchanged();
    print_test_summary(SCALAPACK_PSYMM_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
