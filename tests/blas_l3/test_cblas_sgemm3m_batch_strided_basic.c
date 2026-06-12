/* Stronger coverage for cblas_sgemm3m_batch_strided */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

enum { CBLAS_ORDER_IGNORED = 101 };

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

static void test_cblas_sgemm3m_batch_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("CBLAS_SGEMM3M_BATCH_STRIDED basic");
    TEST_CASE("cblas_sgemm3m_batch_strided: batch_count=0 quick return leaves output unchanged");
    {
        float a[4] = {NAN, -INFINITY, FLT_TRUE_MIN, -0.0F};
        float b[4] = {INFINITY, NAN, -FLT_TRUE_MIN, 0.0F};
        float c[8] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F, -FLT_TRUE_MIN, NAN};
        float expected[8] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F, -FLT_TRUE_MIN, NAN};

        cblas_sgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 2, 1.25F, a, 2, 4LL, b, 2, 4LL, -0.5F, c, 2,
                                    4LL, 0);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 8, 0.0F), "batch_count zero");
    }
}

static void test_cblas_sgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cblas_sgemm3m_batch_strided: alpha zero scales each batch without requiring A or B");
    {
        float c[8] = {NAN, -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F, -FLT_TRUE_MIN, NAN};
        float expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] *= -0.5F;
        }

        cblas_sgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 3, 0.0F, NULL, 2, 0LL, NULL, 3, 0LL, -0.5F, c,
                                    2, 4LL, 2);
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 8, 0.0F), "alpha zero null inputs");
    }
}

static void test_cblas_sgemm3m_batch_strided_k_zero_scales_output_by_beta(void) {
    TEST_CASE("cblas_sgemm3m_batch_strided: k=0 scales each batch by beta and preserves guards");
    {
        float a[2] = {1.0F, -2.0F};
        float b[2] = {0.25F, 1.0F};
        float c[12] = {NAN,           -0.0F, INFINITY, FLT_TRUE_MIN, -INFINITY, 0.0F,
                       -FLT_TRUE_MIN, NAN,   0.0F,     -0.0F,        INFINITY,  FLT_TRUE_MIN};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 4; ++index) {
            expected[index] *= -0.5F;
            expected[6 + index] *= -0.5F;
        }

        cblas_sgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 0, 1.25F, a, 2, 1LL, b, 2, 1LL, -0.5F, c, 2,
                                    6LL, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 12, 1.0e-5F), "k zero beta scale");
    }
}

static void test_cblas_sgemm3m_batch_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("cblas_sgemm3m_batch_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        float a[12] = {1.0F, -2.0F, 0.5F, 3.0F, NAN, -INFINITY, 2.0F, 1.5F, -1.0F, 0.25F, INFINITY, -0.0F};
        float b[12] = {0.25F, 1.0F, -1.5F, 2.0F, INFINITY, NAN, -2.0F, 0.75F, 1.25F, -0.5F, -FLT_TRUE_MIN, 0.0F};
        float c[12] = {0.5F, -1.0F, 1.5F, 2.0F, NAN, -INFINITY, -0.25F, 0.75F, -1.5F, 0.5F, INFINITY, FLT_TRUE_MIN};
        float expected[12];
        float a_expected[12];
        float b_expected[12];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_batch_f('N', 'N', 2, 2, 2, 0.75F, a, 2, b, 2, -0.5F, c, 2, expected);
        expected_gemm_batch_f('N', 'N', 2, 2, 2, 0.75F, a + 6, 2, b + 6, 2, -0.5F, c + 6, 2, expected + 6);

        cblas_sgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 2, 0.75F, a, 2, 6LL, b, 2, 6LL, -0.5F, c, 2,
                                    6LL, 2);

        ASSERT_TRUE(compare_float_array_ieee(a, a_expected, 12, 0.0F), "A guards");
        ASSERT_TRUE(compare_float_array_ieee(b, b_expected, 12, 0.0F), "B guards");
        ASSERT_TRUE(compare_float_array_ieee(c, expected, 12, 1.0e-5F), "non-unit stride batches");
    }
}

static void test_cblas_sgemm3m_batch_strided_transpose_matches_formula(void) {
    TEST_CASE("cblas_sgemm3m_batch_strided: transpose batches match explicit formula");
    {
        float a[8] = {1.0F, -2.0F, 0.5F, 3.0F, -1.0F, 1.25F, 2.0F, -0.75F};
        float b[12] = {0.25F, -1.5F, 1.0F, 0.5F, -2.0F, 0.75F, 2.0F, -0.25F, 1.25F, 1.5F, -0.5F, 2.0F};
        float c[12] = {0.5F, -1.0F, 1.5F, 2.0F, -0.25F, 0.75F, -1.5F, 0.5F, 0.25F, -2.0F, 1.0F, -0.5F};
        float expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f('T', 'N', 2, 3, 2, 1.25F, a, 2, b, 2, -0.25F, c, 2, expected);
        expected_gemm_batch_f('T', 'N', 2, 3, 2, 1.25F, a + 4, 2, b + 6, 2, -0.25F, c + 6, 2, expected + 6);

        cblas_sgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'T', 'N', 2, 3, 2, 1.25F, a, 2, 4LL, b, 2, 6LL, -0.25F, c, 2,
                                    6LL, 2);

        ASSERT_TRUE(compare_float_array_ieee(c, expected, 12, 1.0e-5F), "transpose batches");
    }
}

int main(void) {
    srand(42);
    test_cblas_sgemm3m_batch_strided_batch_count_zero_quick_return();
    test_cblas_sgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches();
    test_cblas_sgemm3m_batch_strided_k_zero_scales_output_by_beta();
    test_cblas_sgemm3m_batch_strided_non_unit_stride_matches_formula();
    test_cblas_sgemm3m_batch_strided_transpose_matches_formula();
    print_test_summary("cblas_sgemm3m_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
