#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_LEFT = 141,
    CBLAS_RIGHT = 142,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122
};

static float symmetric_entry_f(const float *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row > col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void assert_matrix_close_f(const float *actual, const float *expected, int m, int n, int lda, float tol,
                                  const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void expected_symm_f(char side, char uplo, int m, int n, float alpha, const float *a, int lda, const float *b,
                            int ldb, float beta, const float *c_in, int ldc, float *expected) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    sum += symmetric_entry_f(a, lda, upper, row, k) * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    sum += b[row + (k * ldb)] * symmetric_entry_f(a, lda, upper, k, col);
                }
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void test_ssymm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("SSYMM basic");
    TEST_CASE("cblas_ssymm: alpha zero reduces to beta scaling of C");
    {
        float a[4] = {4.0F, 0.0F, 2.0F, 5.0F};
        float b[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4];

        (void)a;
        (void)b;
        for (int idx = 0; idx < 4; ++idx) {
            expected[idx] = -0.5F * c[idx];
        }

        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, 0.0F, a, 2, b, 2, -0.5F, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "alpha zero beta scale");
    }
}

static void test_ssymm_left_upper_ignores_lower_garbage(void) {
    TEST_CASE("cblas_ssymm: left upper storage ignores lower triangle garbage");
    {
        float a[9] = {6.0F, 50.0F, -30.0F, 1.0F, 5.0F, 11.0F, -0.5F, 2.0F, 4.0F};
        float b[6] = {1.0F, -2.0F, 0.75F, 3.0F, -1.0F, 2.5F};
        float c[6] = {0.5F, -1.0F, 3.0F, 2.0F, -0.5F, 1.5F};
        float c_in[6];
        float expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_f('L', 'U', 3, 2, 1.25F, a, 3, b, 3, -0.75F, c_in, 3, expected);
        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, 1.25F, a, 3, b, 3, -0.75F, c, 3);
        assert_matrix_close_f(c, expected, 3, 2, 3, 1.0e-5F, "left upper explicit");
    }
}

static void test_ssymm_right_lower_matches_explicit_product(void) {
    TEST_CASE("cblas_ssymm: right lower storage matches explicit symmetric product");
    {
        float a[9] = {2.0F, 1.0F, -0.5F, 40.0F, 3.0F, 2.5F, -12.0F, 15.0F, 5.0F};
        float b[6] = {1.0F, 0.25F, -2.5F, 3.0F, -1.0F, 0.75F};
        float c[6] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F};
        float c_in[6];
        float expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_f('R', 'L', 2, 3, -0.5F, a, 3, b, 2, 0.75F, c_in, 2, expected);
        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 3, -0.5F, a, 3, b, 2, 0.75F, c, 2);
        assert_matrix_close_f(c, expected, 2, 3, 2, 1.0e-5F, "right lower explicit");
    }
}

static void test_ssymm_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_ssymm: upper and lower storage produce the same result for the same symmetric matrix");
    {
        float upper[9] = {3.0F, 99.0F, -50.0F, 1.5F, 4.0F, 25.0F, -2.0F, 0.75F, 6.0F};
        float lower[9] = {3.0F, 1.5F, -2.0F, -33.0F, 4.0F, 0.75F, 14.0F, 18.0F, 6.0F};
        float b[6] = {1.0F, -1.5F, 0.25F, 2.5F, -0.5F, 1.25F};
        float c_upper[6] = {0.5F, 1.0F, -2.0F, 0.75F, -1.0F, 2.0F};
        float c_lower[6];

        memcpy(c_lower, c_upper, sizeof(c_upper));
        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, 1.0F, upper, 3, b, 3, 0.5F, c_upper, 3);
        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 3, 2, 1.0F, lower, 3, b, 3, 0.5F, c_lower, 3);
        assert_matrix_close_f(c_upper, c_lower, 3, 2, 3, 1.0e-5F, "upper lower equivalence");
    }
}

static void test_ssymm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_ssymm: row-major left upper matches col-major right lower for square matrices");
    {
        float a[4] = {2.0F, 1.0F, 0.0F, 5.0F};
        float b_col[4] = {1.0F, 2.0F, -1.0F, 0.5F};
        float c_col[4] = {0.25F, -0.75F, 2.0F, -1.5F};
        float b_row[4];
        float c_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        memcpy(c_row, c_col, sizeof(c_col));
        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 2, 1.0F, a, 2, b_col, 2, 0.5F, c_col, 2);
        cblas_ssymm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, 1.0F, a, 2, b_row, 2, 0.5F, c_row, 2);
        assert_matrix_close_f(c_row, c_col, 2, 2, 2, 1.0e-5F, "row-major flip");
    }
}

static void test_ssymm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_ssymm: zero dimension quick return leaves C unchanged");
    {
        float a[4] = {4.0F, 0.0F, 2.0F, 5.0F};
        float b[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float original[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 0, 2, 1.25F, a, 2, b, 2, -0.5F, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, original, 4, 0.0F), "zero dimension");
    }
}

static void test_ssymm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_ssymm: invalid ldc leaves C unchanged");
    {
        float a[4] = {4.0F, 0.0F, 2.0F, 5.0F};
        float b[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float original[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, 1.25F, a, 2, b, 2, -0.5F, c, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, original, 4, 0.0F), "invalid ldc");
    }
}

static void test_ssymm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_ssymm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int ldb = 4;
        int ldc = 4;
        float a_storage[10] = {50.0F, 6.0F, 51.0F, 52.0F, 53.0F, 1.0F, 5.0F, 54.0F, 55.0F, 56.0F};
        float b_storage[10] = {60.0F, 1.0F, -2.0F, 61.0F, 62.0F, 0.75F, 3.0F, 63.0F, 64.0F, 65.0F};
        float c_storage[10] = {70.0F, 0.5F, -1.0F, 71.0F, 72.0F, 3.0F, 2.0F, 73.0F, 74.0F, 75.0F};
        float a_expected[10];
        float b_expected[10];
        float c_expected[10];
        float expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        expected_symm_f('L', 'U', m, n, 1.25F, &a_storage[1], lda, &b_storage[1], ldb, -0.75F, &c_storage[1], ldc,
                        expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_ssymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, m, n, 1.25F, &a_storage[1], lda, &b_storage[1], ldb,
                    -0.75F, &c_storage[1], ldc);

        ASSERT_TRUE(compare_float_array_ieee(a_storage, a_expected, 10, 0.0F), "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(b_storage, b_expected, 10, 0.0F), "offset submatrix B storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(c_storage, c_expected, 10, 1.0e-5F),
                    "offset submatrix C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_ssymm_alpha_zero_scales_c_by_beta();
    test_ssymm_left_upper_ignores_lower_garbage();
    test_ssymm_right_lower_matches_explicit_product();
    test_ssymm_upper_and_lower_storage_agree();
    test_ssymm_row_major_flip_matches_col_major();
    test_ssymm_zero_dimension_quick_return_leaves_c_unchanged();
    test_ssymm_invalid_ldc_leaves_c_unchanged();
    test_ssymm_offset_submatrices_match_expected();
    print_test_summary("ssymm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

