#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_LEFT = 141,
    CBLAS_RIGHT = 142,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122,
    CBLAS_NON_UNIT = 131,
    CBLAS_UNIT = 132
};

static float triangular_dense_entry_f(const float *a, int lda, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        return unit_diag ? 1.0F : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : 0.0F;
    }

    return (row > col) ? a[row + (col * lda)] : 0.0F;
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

static void apply_trmm_expected_f(char side, char uplo, char transa, char diag, int m, int n, float alpha,
                                  const float *a, int lda, const float *b, int ldb, float *out) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    float a_val = (transa == 'N' || transa == 'n')
                                      ? triangular_dense_entry_f(a, lda, upper, unit_diag, row, k)
                                      : triangular_dense_entry_f(a, lda, upper, unit_diag, k, row);
                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    float a_val = (transa == 'N' || transa == 'n')
                                      ? triangular_dense_entry_f(a, lda, upper, unit_diag, k, col)
                                      : triangular_dense_entry_f(a, lda, upper, unit_diag, col, k);
                    sum += b[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }
}

static void test_strmm_alpha_zero_zeros_output(void) {
    TEST_SUITE("STRMM basic");
    TEST_CASE("cblas_strmm: alpha zero clears the output matrix without requiring A");
    {
        float b[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 0.0F, NULL, 0, b,
                    2);
        ASSERT_TRUE(compare_float_array_ieee(b, expected, 4, 0.0F), "alpha zero");
    }
}

static void test_strmm_left_upper_unit_diagonal(void) {
    TEST_CASE("cblas_strmm: left upper unit diagonal ignores stored diagonal values");
    {
        float a[9] = {9.0F, 0.0F, 0.0F, 1.0F, 7.0F, 0.0F, -0.5F, 5.0F, 3.0F};
        float b[6] = {1.0F, 2.0F, -0.25F, 0.5F, -1.0F, 3.0F};
        float original[6];
        float expected[6];

        memcpy(original, b, sizeof(b));
        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 2, 1.0F, a, 3, b, 3);
        apply_trmm_expected_f('L', 'U', 'N', 'U', 3, 2, 1.0F, a, 3, original, 3, expected);
        assert_matrix_close_f(b, expected, 3, 2, 3, 1.0e-5F, "left unit diag");
    }
}

static void test_strmm_left_upper_transpose(void) {
    TEST_CASE("cblas_strmm: left upper transpose matches explicit triangular multiply");
    {
        float a[9] = {2.0F, 0.0F, 0.0F, 1.0F, 4.0F, 0.0F, -0.75F, 5.0F, 3.0F};
        float b[6] = {1.0F, -1.0F, 0.5F, 2.0F, 1.5F, -0.5F};
        float original[6];
        float expected[6];

        memcpy(original, b, sizeof(b));
        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 2, 1.0F, a, 3, b, 3);
        apply_trmm_expected_f('L', 'U', 'T', 'N', 3, 2, 1.0F, a, 3, original, 3, expected);
        assert_matrix_close_f(b, expected, 3, 2, 3, 1.0e-5F, "left transpose");
    }
}

static void test_strmm_right_lower_nonunit(void) {
    TEST_CASE("cblas_strmm: right lower no-transpose matches explicit triangular multiply");
    {
        float a[4] = {2.0F, 1.0F, 0.0F, 3.0F};
        float b[6] = {3.0F, -2.0F, 1.0F, 0.25F, 2.5F, -0.75F};
        float original[6];
        float expected[6];

        memcpy(original, b, sizeof(b));
        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 2, 0.5F, a, 2, b, 3);
        apply_trmm_expected_f('R', 'L', 'N', 'N', 3, 2, 0.5F, a, 2, original, 3, expected);
        assert_matrix_close_f(b, expected, 3, 2, 3, 1.0e-5F, "right lower");
    }
}

static void test_strmm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_strmm: row-major left upper no-trans matches col-major right lower transpose for square matrices");
    {
        float a[4] = {2.0F, -1.0F, 0.0F, 3.0F};
        float b_col[4] = {1.0F, -2.0F, 0.75F, -1.5F};
        float b_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 2, 2, 1.0F, a, 2, b_col, 2);
        cblas_strmm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 1.0F, a, 2, b_row,
                    2);
        assert_matrix_close_f(b_row, b_col, 2, 2, 2, 1.0e-5F, "row-major flip");
    }
}

static void test_strmm_zero_dimension_quick_return_leaves_b_unchanged(void) {
    TEST_CASE("cblas_strmm: zero dimension quick return leaves B unchanged");
    {
        float a[4] = {7.0F, 0.0F, -1.0F, 3.0F};
        float b[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float original[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 2, 1.5F, a, 2, b, 2);
        ASSERT_TRUE(compare_float_array_ieee(b, original, 4, 0.0F), "zero dimension");
    }
}

static void test_strmm_invalid_ldb_leaves_b_unchanged(void) {
    TEST_CASE("cblas_strmm: invalid ldb leaves B unchanged");
    {
        float a[4] = {7.0F, 0.0F, -1.0F, 3.0F};
        float b[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float original[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 1.5F, a, 2, b, 0);
        ASSERT_TRUE(compare_float_array_ieee(b, original, 4, 0.0F), "invalid ldb");
    }
}

static void test_strmm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_strmm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int ldb = 4;
        float a_storage[10] = {50.0F, 2.0F, 51.0F, 52.0F, 53.0F, -1.0F, 3.0F, 54.0F, 55.0F, 56.0F};
        float b_storage[10] = {60.0F, 1.0F, -2.0F, 61.0F, 62.0F, 0.75F, -1.5F, 63.0F, 64.0F, 65.0F};
        float a_expected[10];
        float b_expected[10];
        float original_storage[10];
        float expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(original_storage, b_storage, sizeof(b_storage));
        apply_trmm_expected_f('L', 'U', 'N', 'N', m, n, 1.25F, &a_storage[1], lda, &original_storage[1], ldb, expected);
        b_expected[1] = expected[0];
        b_expected[2] = expected[1];
        b_expected[5] = expected[2];
        b_expected[6] = expected[3];

        cblas_strmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, m, n, 1.25F,
                    &a_storage[1], lda, &b_storage[1], ldb);

        ASSERT_TRUE(compare_float_array_ieee(a_storage, a_expected, 10, 0.0F), "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(b_storage, b_expected, 10, 1.0e-5F),
                    "offset submatrix B storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_strmm_alpha_zero_zeros_output();
    test_strmm_left_upper_unit_diagonal();
    test_strmm_left_upper_transpose();
    test_strmm_right_lower_nonunit();
    test_strmm_row_major_flip_matches_col_major();
    test_strmm_zero_dimension_quick_return_leaves_b_unchanged();
    test_strmm_invalid_ldb_leaves_b_unchanged();
    test_strmm_offset_submatrices_match_expected();
    print_test_summary("strmm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

