#ifndef SCALAPACK_PSYR2K_FN
#error SCALAPACK_PSYR2K_FN must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2K_LABEL
#error SCALAPACK_PSYR2K_LABEL must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2K_TYPE
#error SCALAPACK_PSYR2K_TYPE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2K_VALUE
#error SCALAPACK_PSYR2K_VALUE must be defined before including this template.
#endif

#ifndef SCALAPACK_PSYR2K_ASSERT_EQ
#error SCALAPACK_PSYR2K_ASSERT_EQ must be defined before including this template.
#endif

#include "../test_common.h"
#include <stdio.h>
#include <string.h>

static SCALAPACK_PSYR2K_TYPE psyr2k_term1(const SCALAPACK_PSYR2K_TYPE *a, int lda, const SCALAPACK_PSYR2K_TYPE *b,
                                          int ldb, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static SCALAPACK_PSYR2K_TYPE psyr2k_term2(const SCALAPACK_PSYR2K_TYPE *a, int lda, const SCALAPACK_PSYR2K_TYPE *b,
                                          int ldb, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

static void psyr2k_assert_triangle_close(const SCALAPACK_PSYR2K_TYPE *actual,
                                         const SCALAPACK_PSYR2K_TYPE *expected, int n, int ldc, char uplo,
                                         const char *label_prefix) {
    int lower = (uplo == 'L' || uplo == 'l');

    for (int column = 0; column < n; ++column) {
        int row_start = lower ? column : 0;
        int row_end = lower ? (n - 1) : column;

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];

            snprintf(label, sizeof(label), "%s C[%d,%d]", label_prefix, row, column);
            SCALAPACK_PSYR2K_ASSERT_EQ(actual[row + (column * ldc)], expected[row + (column * n)], label);
        }
    }
}

static void psyr2k_expected(char uplo, char trans, int n, int k, SCALAPACK_PSYR2K_TYPE alpha,
                            const SCALAPACK_PSYR2K_TYPE *a, int lda, const SCALAPACK_PSYR2K_TYPE *b, int ldb,
                            SCALAPACK_PSYR2K_TYPE beta, const SCALAPACK_PSYR2K_TYPE *c_in, int ldc,
                            SCALAPACK_PSYR2K_TYPE *expected) {
    int lower = (uplo == 'L' || uplo == 'l');

    for (int column = 0; column < n; ++column) {
        int row_start = lower ? column : 0;
        int row_end = lower ? (n - 1) : column;

        for (int row = row_start; row <= row_end; ++row) {
            SCALAPACK_PSYR2K_TYPE sum = SCALAPACK_PSYR2K_VALUE(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += psyr2k_term1(a, lda, b, ldb, trans, row, column, index);
                sum += psyr2k_term2(a, lda, b, ldb, trans, row, column, index);
            }

            expected[row + (column * n)] = (alpha * sum) + (beta * c_in[row + (column * ldc)]);
        }
    }
}

static void test_upper_no_trans_ignores_offsets(void) {
    TEST_SUITE(SCALAPACK_PSYR2K_LABEL " basic");
    TEST_CASE(SCALAPACK_PSYR2K_LABEL ": upper no-trans ignores offsets and descriptors");

    {
        char uplo = 'U';
        char trans = 'N';
        int n = 3;
        int k = 2;
        int ia = 17;
        int ja = 19;
        int ib = 23;
        int jb = 29;
        int ic = 31;
        int jc = 37;
        int desca[9] = {41, 42, 43, 44, 45, 46, 47, 48, 49};
        int descb[9] = {51, 52, 53, 54, 55, 56, 57, 58, 59};
        int descc[9] = {61, 62, 63, 64, 65, 66, 67, 68, 69};
        SCALAPACK_PSYR2K_TYPE alpha = SCALAPACK_PSYR2K_VALUE(1.25, -0.5);
        SCALAPACK_PSYR2K_TYPE beta = SCALAPACK_PSYR2K_VALUE(-0.5, 0.75);
        SCALAPACK_PSYR2K_TYPE a[6] = {
            SCALAPACK_PSYR2K_VALUE(1.0, 2.0),
            SCALAPACK_PSYR2K_VALUE(-1.5, 0.5),
            SCALAPACK_PSYR2K_VALUE(0.25, -0.75),
            SCALAPACK_PSYR2K_VALUE(2.5, -1.0),
            SCALAPACK_PSYR2K_VALUE(-0.5, 3.0),
            SCALAPACK_PSYR2K_VALUE(1.25, 0.5),
        };
        SCALAPACK_PSYR2K_TYPE b[6] = {
            SCALAPACK_PSYR2K_VALUE(-0.25, 1.5),
            SCALAPACK_PSYR2K_VALUE(0.75, -1.25),
            SCALAPACK_PSYR2K_VALUE(2.0, 0.5),
            SCALAPACK_PSYR2K_VALUE(1.0, -2.0),
            SCALAPACK_PSYR2K_VALUE(-1.5, 1.0),
            SCALAPACK_PSYR2K_VALUE(0.5, 2.25),
        };
        SCALAPACK_PSYR2K_TYPE c[9] = {
            SCALAPACK_PSYR2K_VALUE(0.5, -0.5),
            SCALAPACK_PSYR2K_VALUE(1.0, 1.5),
            SCALAPACK_PSYR2K_VALUE(-2.0, 0.25),
            SCALAPACK_PSYR2K_VALUE(0.75, -1.25),
            SCALAPACK_PSYR2K_VALUE(-1.0, 2.0),
            SCALAPACK_PSYR2K_VALUE(2.0, 2.5),
            SCALAPACK_PSYR2K_VALUE(4.0, -3.0),
            SCALAPACK_PSYR2K_VALUE(1.25, 0.75),
            SCALAPACK_PSYR2K_VALUE(-0.25, 1.5),
        };
        SCALAPACK_PSYR2K_TYPE c_in[9];
        SCALAPACK_PSYR2K_TYPE expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        psyr2k_expected(uplo, trans, n, k, alpha, a, n, b, n, beta, c_in, n, expected);

        SCALAPACK_PSYR2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic,
                            &jc, descc);

        psyr2k_assert_triangle_close(c, expected, n, n, uplo, SCALAPACK_PSYR2K_LABEL " upper no-trans");
    }
}

static void test_lower_trans_uses_k_based_leading_dimensions(void) {
    TEST_CASE(SCALAPACK_PSYR2K_LABEL ": lower trans uses k-based leading dimensions");

    {
        char uplo = 'L';
        char trans = 'T';
        int n = 3;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PSYR2K_TYPE alpha = SCALAPACK_PSYR2K_VALUE(0.75, 0.25);
        SCALAPACK_PSYR2K_TYPE beta = SCALAPACK_PSYR2K_VALUE(0.5, -0.25);
        SCALAPACK_PSYR2K_TYPE a[6] = {
            SCALAPACK_PSYR2K_VALUE(1.0, -1.0),
            SCALAPACK_PSYR2K_VALUE(0.25, 2.0),
            SCALAPACK_PSYR2K_VALUE(-2.5, 1.5),
            SCALAPACK_PSYR2K_VALUE(3.0, 0.5),
            SCALAPACK_PSYR2K_VALUE(-1.0, -0.5),
            SCALAPACK_PSYR2K_VALUE(0.75, 2.25),
        };
        SCALAPACK_PSYR2K_TYPE b[6] = {
            SCALAPACK_PSYR2K_VALUE(-1.5, 0.25),
            SCALAPACK_PSYR2K_VALUE(2.0, -1.0),
            SCALAPACK_PSYR2K_VALUE(0.5, 1.75),
            SCALAPACK_PSYR2K_VALUE(1.25, -0.5),
            SCALAPACK_PSYR2K_VALUE(-0.75, 2.5),
            SCALAPACK_PSYR2K_VALUE(3.0, -1.5),
        };
        SCALAPACK_PSYR2K_TYPE c[9] = {
            SCALAPACK_PSYR2K_VALUE(0.25, -0.75),
            SCALAPACK_PSYR2K_VALUE(-1.5, 0.5),
            SCALAPACK_PSYR2K_VALUE(2.0, 1.0),
            SCALAPACK_PSYR2K_VALUE(-0.5, 1.5),
            SCALAPACK_PSYR2K_VALUE(1.25, -2.0),
            SCALAPACK_PSYR2K_VALUE(0.0, 0.5),
            SCALAPACK_PSYR2K_VALUE(3.0, -1.0),
            SCALAPACK_PSYR2K_VALUE(-2.0, 0.25),
            SCALAPACK_PSYR2K_VALUE(0.5, 1.75),
        };
        SCALAPACK_PSYR2K_TYPE c_in[9];
        SCALAPACK_PSYR2K_TYPE expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        psyr2k_expected(uplo, trans, n, k, alpha, a, k, b, k, beta, c_in, n, expected);

        SCALAPACK_PSYR2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic,
                            &jc, descc);

        psyr2k_assert_triangle_close(c, expected, n, n, uplo, SCALAPACK_PSYR2K_LABEL " lower trans");
    }
}

static void test_k_zero_scales_stored_triangle_by_beta(void) {
    TEST_CASE(SCALAPACK_PSYR2K_LABEL ": k = 0 scales stored triangle by beta");

    {
        char uplo = 'U';
        char trans = 'N';
        int n = 3;
        int k = 0;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PSYR2K_TYPE alpha = SCALAPACK_PSYR2K_VALUE(2.0, -1.0);
        SCALAPACK_PSYR2K_TYPE beta = SCALAPACK_PSYR2K_VALUE(-0.5, 0.75);
        SCALAPACK_PSYR2K_TYPE a[1] = {SCALAPACK_PSYR2K_VALUE(123.0, -456.0)};
        SCALAPACK_PSYR2K_TYPE b[1] = {SCALAPACK_PSYR2K_VALUE(-42.0, 17.0)};
        SCALAPACK_PSYR2K_TYPE c[9] = {
            SCALAPACK_PSYR2K_VALUE(1.0, -2.0),
            SCALAPACK_PSYR2K_VALUE(9.0, 9.0),
            SCALAPACK_PSYR2K_VALUE(8.0, -1.0),
            SCALAPACK_PSYR2K_VALUE(0.5, 3.0),
            SCALAPACK_PSYR2K_VALUE(-1.5, 0.25),
            SCALAPACK_PSYR2K_VALUE(7.0, 2.0),
            SCALAPACK_PSYR2K_VALUE(-6.0, 4.0),
            SCALAPACK_PSYR2K_VALUE(3.5, -0.5),
            SCALAPACK_PSYR2K_VALUE(2.0, -0.5),
        };
        SCALAPACK_PSYR2K_TYPE c_in[9];
        SCALAPACK_PSYR2K_TYPE expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        psyr2k_expected(uplo, trans, n, k, alpha, a, n, b, n, beta, c_in, n, expected);

        SCALAPACK_PSYR2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic,
                            &jc, descc);

        psyr2k_assert_triangle_close(c, expected, n, n, uplo, SCALAPACK_PSYR2K_LABEL " k zero beta");
    }
}

static void test_zero_n_quick_return_leaves_c_unchanged(void) {
    TEST_CASE(SCALAPACK_PSYR2K_LABEL ": n = 0 quick return leaves C unchanged");

    {
        char uplo = 'L';
        char trans = 'T';
        int n = 0;
        int k = 2;
        int ia = 1;
        int ja = 1;
        int ib = 1;
        int jb = 1;
        int ic = 1;
        int jc = 1;
        int desca[9] = {0};
        int descb[9] = {0};
        int descc[9] = {0};
        SCALAPACK_PSYR2K_TYPE alpha = SCALAPACK_PSYR2K_VALUE(1.0, 0.0);
        SCALAPACK_PSYR2K_TYPE beta = SCALAPACK_PSYR2K_VALUE(0.5, 0.0);
        SCALAPACK_PSYR2K_TYPE a[6] = {
            SCALAPACK_PSYR2K_VALUE(1.0, 2.0),
            SCALAPACK_PSYR2K_VALUE(3.0, 4.0),
            SCALAPACK_PSYR2K_VALUE(5.0, 6.0),
            SCALAPACK_PSYR2K_VALUE(7.0, 8.0),
            SCALAPACK_PSYR2K_VALUE(9.0, 10.0),
            SCALAPACK_PSYR2K_VALUE(11.0, 12.0),
        };
        SCALAPACK_PSYR2K_TYPE b[6] = {
            SCALAPACK_PSYR2K_VALUE(-1.0, -2.0),
            SCALAPACK_PSYR2K_VALUE(-3.0, -4.0),
            SCALAPACK_PSYR2K_VALUE(-5.0, -6.0),
            SCALAPACK_PSYR2K_VALUE(-7.0, -8.0),
            SCALAPACK_PSYR2K_VALUE(-9.0, -10.0),
            SCALAPACK_PSYR2K_VALUE(-11.0, -12.0),
        };
        SCALAPACK_PSYR2K_TYPE c[4] = {
            SCALAPACK_PSYR2K_VALUE(-1.0, 1.0),
            SCALAPACK_PSYR2K_VALUE(2.0, -2.0),
            SCALAPACK_PSYR2K_VALUE(3.0, -3.0),
            SCALAPACK_PSYR2K_VALUE(4.0, -4.0),
        };
        SCALAPACK_PSYR2K_TYPE expected[4];

        memcpy(expected, c, sizeof(c));

        SCALAPACK_PSYR2K_FN(&uplo, &trans, &n, &k, &alpha, a, &ia, &ja, desca, b, &ib, &jb, descb, &beta, c, &ic,
                            &jc, descc);

        for (int index = 0; index < 4; ++index) {
            char label[96];

            snprintf(label, sizeof(label), "%s quick return C[%d]", SCALAPACK_PSYR2K_LABEL, index);
            SCALAPACK_PSYR2K_ASSERT_EQ(c[index], expected[index], label);
        }
    }
}

int main(void) {
    reset_test_stats();
    test_upper_no_trans_ignores_offsets();
    test_lower_trans_uses_k_based_leading_dimensions();
    test_k_zero_scales_stored_triangle_by_beta();
    test_zero_n_quick_return_leaves_c_unchanged();
    print_test_summary(SCALAPACK_PSYR2K_LABEL);
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
