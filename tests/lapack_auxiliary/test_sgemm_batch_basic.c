/* Stronger coverage for sgemm_batch */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static float gemm_entry_f(const float *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_batch_f(char trans_a, char trans_b, int m, int n, int k, float alpha, const float *a, int lda,
                                  const float *b, int ldb, float beta, const float *c_in, int ldc, float *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            float sum = 0.0F;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, lda, trans_a, row, index) * gemm_entry_f(b, ldb, trans_b, index, col);
            }

            expected[matrix_index(ldc, row, col)] = (alpha * sum) + (beta * c_in[matrix_index(ldc, row, col)]);
        }
    }
}

static void assert_matrix_close_f(const float *actual, const float *expected, int ldc, int m, int n, float tol,
                                  const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_FLT(actual[matrix_index(ldc, row, col)], expected[matrix_index(ldc, row, col)], tol, label);
        }
    }
}

static void assert_buffer_unchanged_f(const float *actual, const float *expected, int length, float tol,
                                      const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        ASSERT_EQ_FLT(actual[index], expected[index], tol, label);
    }
}

static void test_sgemm_batch_count_zero_quick_return(void) {
    TEST_SUITE("SGEMM_BATCH basic");
    TEST_CASE("sgemm_batch: batch_count=0 quick return leaves output unchanged");
    {
        float a[4] = {1.0F, -2.0F, 0.5F, 3.0F};
        float b[4] = {0.25F, 1.0F, -1.5F, 2.0F};
        float c[8] = {0.5F, -1.0F, 1.5F, 2.0F, -0.25F, 0.75F, -1.5F, 0.5F};
        float expected[8];

        memcpy(expected, c, sizeof(c));
        sgemm_batch('N', 'N', 2, 2, 2, 1.25F, a, 2, b, 2, -0.5F, c, 2, 0);
        assert_buffer_unchanged_f(c, expected, 8, 0.0F, "batch_count zero");
    }
}

static void test_sgemm_batch_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("sgemm_batch: alpha zero scales each batch without requiring A or B");
    {
        float c[8] = {0.5F, -1.0F, 1.5F, 2.0F, -0.25F, 0.75F, -1.5F, 0.5F};
        float expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] *= -0.5F;
        }

        sgemm_batch('N', 'N', 2, 2, 3, 0.0F, NULL, 2, NULL, 3, -0.5F, c, 2, 2);
        assert_buffer_unchanged_f(c, expected, 8, 1.0e-6F, "alpha zero null inputs");
    }
}

static void test_sgemm_batch_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("sgemm_batch: k=0 scales each batch without requiring A or B");
    {
        float c[12] = {0.5F, -1.0F, NAN, 1.5F, 2.0F, NAN, -0.25F, 0.75F, NAN, -1.5F, 0.5F, NAN};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f('N', 'N', 2, 2, 0, 1.25F, NULL, 0, NULL, 0, -0.5F, c, 3, expected);
        expected_gemm_batch_f('N', 'N', 2, 2, 0, 1.25F, NULL, 0, NULL, 0, -0.5F, c + 6, 3, expected + 6);

        sgemm_batch('N', 'N', 2, 2, 0, 1.25F, NULL, 0, NULL, 0, -0.5F, c, 3, 2);

        assert_matrix_close_f(c, expected, 3, 2, 2, 1.0e-5F, "k zero batch0");
        assert_matrix_close_f(c + 6, expected + 6, 3, 2, 2, 1.0e-5F, "k zero batch1");
        ASSERT_TRUE(isnan(c[2]), "k zero batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[5]), "k zero batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(c[8]), "k zero batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[11]), "k zero batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_sgemm_batch_padded_batches_match_formula(void) {
    TEST_CASE("sgemm_batch: padded batches match explicit formula and preserve NAN guards");
    {
        float a[12] = {1.0F, -2.0F, NAN, 0.5F, 3.0F, NAN, 2.0F, 1.5F, NAN, -1.0F, 0.25F, NAN};
        float b[12] = {0.25F, -1.5F, NAN, 1.0F, 0.5F, NAN, -2.0F, 1.25F, NAN, 0.75F, -0.5F, NAN};
        float c[12] = {0.5F, -1.0F, NAN, 1.5F, 2.0F, NAN, -0.25F, 0.75F, NAN, -1.5F, 0.5F, NAN};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f('N', 'N', 2, 2, 2, 0.75F, a, 3, b, 3, -0.5F, c, 3, expected);
        expected_gemm_batch_f('N', 'N', 2, 2, 2, 0.75F, a + 6, 3, b + 6, 3, -0.5F, c + 6, 3, expected + 6);

        sgemm_batch('N', 'N', 2, 2, 2, 0.75F, a, 3, b, 3, -0.5F, c, 3, 2);

        assert_matrix_close_f(c, expected, 3, 2, 2, 1.0e-5F, "padded batch0");
        assert_matrix_close_f(c + 6, expected + 6, 3, 2, 2, 1.0e-5F, "padded batch1");
        ASSERT_TRUE(isnan(c[2]), "batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[5]), "batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(c[8]), "batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(c[11]), "batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_sgemm_batch_transpose_matches_formula(void) {
    TEST_CASE("sgemm_batch: transpose batches match explicit formula");
    {
        float a[8] = {1.0F, -2.0F, 0.5F, 3.0F, -1.0F, 1.25F, 2.0F, -0.75F};
        float b[12] = {0.25F, -1.5F, 1.0F, 0.5F, -2.0F, 0.75F, 2.0F, -0.25F, 1.25F, 1.5F, -0.5F, 2.0F};
        float c[12] = {0.5F, -1.0F, 1.5F, 2.0F, -0.25F, 0.75F, -1.5F, 0.5F, 0.25F, -2.0F, 1.0F, -0.5F};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f('T', 'N', 2, 3, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, expected);
        expected_gemm_batch_f('T', 'N', 2, 3, 2, 1.25F, a + 4, 2, b + 6, 2, -0.25F, c + 6, 2, expected + 6);

        sgemm_batch('T', 'N', 2, 3, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, 2);

        assert_matrix_close_f(c, expected, 2, 2, 3, 1.0e-5F, "transpose batch0");
        assert_matrix_close_f(c + 6, expected + 6, 2, 2, 3, 1.0e-5F, "transpose batch1");
    }
}

int main(void) {
    srand(42);
    test_sgemm_batch_count_zero_quick_return();
    test_sgemm_batch_alpha_zero_scales_c_without_input_batches();
    test_sgemm_batch_k_zero_scales_c_without_input_batches();
    test_sgemm_batch_padded_batches_match_formula();
    test_sgemm_batch_transpose_matches_formula();
    print_test_summary("sgemm_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
