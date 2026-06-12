#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static float gemm_entry_f(const float *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_f(char trans_a, char trans_b, int m, int n, int k, float alpha, const float *a, int lda,
                            const float *b, int ldb, float beta, const float *c_in, int ldc, float *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float sum = 0.0F;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, lda, trans_a, row, index) * gemm_entry_f(b, ldb, trans_b, index, col);
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_matrix_close_f(const float *actual, const float *expected, int m, int n, int ldc, float tol,
                                  const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[row + (col * ldc)], expected[row + (col * m)], tol, label);
        }
    }
}

static void assert_row_major_matches_col_major_f(const float *row_major, const float *col_major, int m, int n,
                                                 int row_ld, int col_ld, float tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(row_major[(row * row_ld) + col], col_major[col + (row * col_ld)], tol, label);
        }
    }
}

static void test_sgemm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("SGEMM basic");
    TEST_CASE("cblas_sgemm: alpha zero still scales C by beta");
    {
        float a[6] = {1.0F, 2.0F, 3.0F, 4.0F, -1.0F, 0.5F};
        float b[4] = {5.0F, 6.0F, 7.0F, 8.0F};
        float c[6] = {NAN, -0.0F, INFINITY, -INFINITY, 1.0F, -1.0F};
        float expected[6];

        (void)a;
        (void)b;
        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = -0.5F * c[idx];
        }

        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.0F, a, 3, b, 2, -0.5F, c, 3);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 6, 0.0F), "alpha zero beta scale");
    }
}

static void test_sgemm_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_sgemm: no-transpose path matches explicit matrix product");
    {
        float a[6] = {1.0F, -1.5F, 0.25F, 2.5F, -0.5F, 1.25F};
        float b[4] = {-0.25F, 0.75F, 2.0F, 1.0F};
        float c[6] = {0.5F, 1.0F, -2.0F, 0.75F, -1.0F, 2.0F};
        float c_in[6];
        float expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_f('N', 'N', 3, 2, 2, 1.25F, a, 3, b, 2, -0.5F, c_in, 3, expected);
        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 1.25F, a, 3, b, 2, -0.5F, c, 3);
        assert_matrix_close_f(c, expected, 3, 2, 3, 1.0e-5F, "no-trans explicit");
    }
}

static void test_sgemm_transpose_paths_match_formula(void) {
    TEST_CASE("cblas_sgemm: transpose paths match explicit formula");
    {
        float a[4] = {1.0F, -1.5F, 0.25F, 2.5F};
        float b[6] = {-0.25F, 0.75F, 2.0F, 1.0F, -1.5F, 0.5F};
        float c[6] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F};
        float c_in[6];
        float expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_f('T', 'T', 2, 3, 2, 0.75F, a, 2, b, 3, 0.5F, c_in, 2, expected);
        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_TRANS, 2, 3, 2, 0.75F, a, 2, b, 3, 0.5F, c, 2);
        assert_matrix_close_f(c, expected, 2, 3, 2, 1.0e-5F, "transpose explicit");
    }
}

static void test_sgemm_row_major_matches_col_major_transform(void) {
    TEST_CASE("cblas_sgemm: row-major wrapper matches transformed col-major call");
    {
        float a[4] = {1.0F, 0.25F, -2.5F, 3.0F};
        float b[6] = {-1.5F, 2.0F, 0.5F, 1.25F, -0.75F, 3.0F};
        float c_col[6] = {0.25F, -1.5F, 2.0F, -0.5F, 1.25F, 0.0F};
        float c_row[6];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.75F, b, 3, a, 2, 0.5F, c_col, 3);
        cblas_sgemm(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 0.75F, a, 2, b, 3, 0.5F, c_row, 3);
        assert_row_major_matches_col_major_f(c_row, c_col, 2, 3, 3, 3, 1.0e-5F, "row-major transform");
    }
}

static void test_sgemm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_sgemm: zero dimension quick return leaves C unchanged");
    {
        float a[1] = {1.0F};
        float b[1] = {2.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 0, 2, 2, 1.25F, a, 1, b, 1, -0.5F, c, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "zero dimension");
    }
}

static void test_sgemm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_sgemm: invalid ldc leaves C unchanged");
    {
        float a[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float b[4] = {0.25F, 1.0F, -1.5F, 2.0F};
        float c[4] = {NAN, -0.0F, INFINITY, -INFINITY};
        float expected[4] = {NAN, -0.0F, INFINITY, -INFINITY};

        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 1.25F, a, 2, b, 2, -0.5F, c, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 4, 0.0F), "invalid ldc");
    }
}

static void test_sgemm_embedded_submatrices_match_expected(void) {
    TEST_CASE("cblas_sgemm: embedded submatrices with padded leading dimensions match expected result");
    {
        int m = 2;
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        float alpha = 1.25F;
        float beta = -0.5F;
        float a_storage[8] = {50.0F, 1.0F, -1.5F, 41.0F, 0.25F, 2.5F, 42.0F, 51.0F};
        float b_storage[8] = {60.0F, -0.25F, 0.75F, 61.0F, 2.0F, 1.0F, 62.0F, 63.0F};
        float c_storage[10] = {70.0F, 0.5F, 1.0F, 71.0F, 72.0F, -2.0F, 0.75F, 73.0F, 74.0F, 75.0F};
        float a_expected[8];
        float b_expected[8];
        float c_expected[10];
        float c_in[10];
        float expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        memcpy(c_in, c_storage, sizeof(c_storage));
        expected_gemm_f('N', 'N', m, n, k, alpha, &a_storage[1], lda, &b_storage[1], ldb, beta, &c_in[1], ldc,
                        expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_sgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, m, n, k, alpha, &a_storage[1], lda, &b_storage[1],
                    ldb, beta, &c_storage[1], ldc);

        ASSERT_TRUE(compare_float_array_ieee(a_storage, a_expected, 8, 0.0F), "embedded A storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(b_storage, b_expected, 8, 0.0F), "embedded B storage preserved");
        ASSERT_TRUE(compare_float_array_ieee(c_storage, c_expected, 10, 1.0e-5F),
                    "embedded C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_sgemm_alpha_zero_scales_c_by_beta();
    test_sgemm_no_trans_matches_explicit_formula();
    test_sgemm_transpose_paths_match_formula();
    test_sgemm_row_major_matches_col_major_transform();
    test_sgemm_zero_dimension_quick_return_leaves_c_unchanged();
    test_sgemm_invalid_ldc_leaves_c_unchanged();
    test_sgemm_embedded_submatrices_match_expected();
    print_test_summary("sgemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

