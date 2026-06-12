#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static int matrix_index(int layout, int ld, int row, int col) {
    return (layout == CBLAS_ROW_MAJOR) ? ((row * ld) + col) : (row + (col * ld));
}

static float gemm_entry_f(const float *matrix, int layout, int ld, int trans, int row, int col) {
    if (trans == CBLAS_NO_TRANS) {
        return matrix[matrix_index(layout, ld, row, col)];
    }

    if (layout == CBLAS_ROW_MAJOR) {
        return matrix[(col * ld) + row];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_batch_f(int layout, int trans_a, int trans_b, int m, int n, int k, float alpha,
                                  const float *a, int lda, const float *b, int ldb, float beta, const float *c_in,
                                  int ldc, float *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            float sum = 0.0F;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, layout, lda, trans_a, row, index) *
                       gemm_entry_f(b, layout, ldb, trans_b, index, col);
            }

            expected[matrix_index(layout, ldc, row, col)] =
                (alpha * sum) + (beta * c_in[matrix_index(layout, ldc, row, col)]);
        }
    }
}

static void assert_matrix_close_f(const float *actual, const float *expected, int layout, int ldc, int m, int n,
                                  float tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[matrix_index(layout, ldc, row, col)], expected[matrix_index(layout, ldc, row, col)],
                          tol, label);
        }
    }
}

static void test_sgemm_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("SGEMM_STRIDED basic");
    TEST_CASE("sgemm_strided: batch_count=0 quick return leaves output unchanged");
    {
        float a[4] = {NAN, -INFINITY, FLT_TRUE_MIN, -0.0F};
        float b[4] = {INFINITY, NAN, -FLT_TRUE_MIN, 0.0F};
        float c[8] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F, -FLT_TRUE_MIN, NAN};
        float expected[8] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F, -FLT_TRUE_MIN, NAN};

        sgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 1.25F, a, 2, 4LL, b, 2, 4LL, -0.5F, c,
                      2, 4LL, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 8, 0.0F), "batch_count zero");
    }
}

static void test_sgemm_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("sgemm_strided: alpha zero scales each batch without requiring A or B");
    {
        float c[8] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F, -FLT_TRUE_MIN, NAN};
        float expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] *= -0.5F;
        }

        sgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 3, 0.0F, NULL, 0, 0LL, NULL, 0, 0LL, -0.5F,
                      c, 2, 4LL, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 8, 0.0F), "alpha zero null inputs");
    }
}

static void test_sgemm_strided_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("sgemm_strided: k=0 scales each batch without requiring A or B");
    {
        float c[12] = {0.5F, -1.0F, 1.5F, 2.0F, NAN, NAN, -0.25F, 0.75F, -1.5F, 0.5F, NAN, NAN};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, 1.25F, NULL, 0, NULL, 0, -0.5F,
                              c, 2, expected);
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, 1.25F, NULL, 0, NULL, 0, -0.5F,
                              c + 6, 2, expected + 6);

        sgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, 1.25F, NULL, 0, 0LL, NULL, 0, 0LL,
                      -0.5F, c, 2, 6LL, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 12, 0.0F), "k zero full buffer");
    }
}

static void test_sgemm_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("sgemm_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        float a[12] = {1.0F, -2.0F, 0.5F, 3.0F, NAN, NAN, 2.0F, 1.5F, -1.0F, 0.25F, NAN, NAN};
        float b[12] = {0.25F, 1.0F, -1.5F, 2.0F, NAN, NAN, -2.0F, 0.75F, 1.25F, -0.5F, NAN, NAN};
        float c[12] = {0.5F, -1.0F, 1.5F, 2.0F, NAN, NAN, -0.25F, 0.75F, -1.5F, 0.5F, NAN, NAN};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 0.75F, a, 2, b, 2, -0.5F, c, 2,
                              expected);
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 0.75F, a + 6, 2, b + 6, 2,
                              -0.5F, c + 6, 2, expected + 6);

        sgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 0.75F, a, 2, 6LL, b, 2, 6LL, -0.5F, c,
                      2, 6LL, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 12, 1.0e-5F), "non-unit stride full buffer");
    }
}

static void test_sgemm_strided_row_major_transpose_matches_formula(void) {
    TEST_CASE("sgemm_strided: row-major transpose batches match explicit formula");
    {
        float a[8] = {1.0F, -2.0F, 0.5F, 3.0F, -1.0F, 1.25F, 2.0F, -0.75F};
        float b[12] = {0.25F, -1.5F, 2.0F, 1.0F, 0.5F, -0.25F, -2.0F, 0.75F, 1.25F, 1.5F, -0.5F, 2.0F};
        float c[12] = {0.5F, -1.0F, 1.5F, 2.0F, -0.25F, 0.75F, -1.5F, 0.5F, 0.25F, -2.0F, 1.0F, -0.5F};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f(CBLAS_ROW_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 1.25F, a, 2, b, 3, -0.25F, c, 3,
                              expected);
        expected_gemm_batch_f(CBLAS_ROW_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 1.25F, a + 4, 2, b + 6, 3, -0.25F,
                              c + 6, 3, expected + 6);

        sgemm_strided(CBLAS_ROW_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 1.25F, a, 2, 4LL, b, 3, 6LL, -0.25F, c, 3,
                      6LL, 2);

        assert_matrix_close_f(c, expected, CBLAS_ROW_MAJOR, 3, 2, 3, 1.0e-5F, "row-major transpose batch0");
        assert_matrix_close_f(c + 6, expected + 6, CBLAS_ROW_MAJOR, 3, 2, 3, 1.0e-5F, "row-major transpose batch1");
    }
}

int main(void) {
    srand(42);
    test_sgemm_strided_batch_count_zero_quick_return();
    test_sgemm_strided_alpha_zero_scales_c_without_input_batches();
    test_sgemm_strided_k_zero_scales_c_without_input_batches();
    test_sgemm_strided_non_unit_stride_matches_formula();
    test_sgemm_strided_row_major_transpose_matches_formula();
    print_test_summary("sgemm_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
