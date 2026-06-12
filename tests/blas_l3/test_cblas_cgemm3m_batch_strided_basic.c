/* Stronger coverage for cblas_cgemm3m_batch_strided */
#include "../test_common.h"
#include <blas_reference.h>
#include <string.h>

enum { CBLAS_ORDER_IGNORED = 101 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static int matrix_index(int ld, int row, int col) {
    return row + (col * ld);
}

static float_complex conjugate_c(float_complex value) {
    return fc(crealf(value), -cimagf(value));
}

static float_complex gemm_entry_c(const float_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[matrix_index(ld, row, col)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjugate_c(matrix[col + (row * ld)]);
}

static void expected_gemm_batch_c(char trans_a, char trans_b, int m, int n, int k, float_complex alpha,
                                  const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta,
                                  const float_complex *c_in, int ldc, float_complex *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            float_complex sum = fc(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_c(a, lda, trans_a, row, index) * gemm_entry_c(b, ldb, trans_b, index, col);
            }

            expected[matrix_index(ldc, row, col)] = (alpha * sum) + (beta * c_in[matrix_index(ldc, row, col)]);
        }
    }
}

static void test_cblas_cgemm3m_batch_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("CBLAS_CGEMM3M_BATCH_STRIDED basic");
    TEST_CASE("cblas_cgemm3m_batch_strided: batch_count=0 quick return leaves output unchanged");
    {
        float_complex a[4] = {fc(NAN, -INFINITY), fc(INFINITY, NAN), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, 0.0F)};
        float_complex b[4] = {fc(-INFINITY, NAN), fc(NAN, -0.0F), fc(INFINITY, -INFINITY),
                              fc(-FLT_TRUE_MIN, FLT_TRUE_MIN)};
        float_complex c[8] = {fc(NAN, -0.0F),     fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN), fc(0.0F, -0.0F),         fc(-0.0F, 0.0F),
                              fc(INFINITY, NAN),  fc(NAN, INFINITY)};
        float_complex expected[8] = {fc(NAN, -0.0F),     fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN), fc(0.0F, -0.0F),         fc(-0.0F, 0.0F),
                                     fc(INFINITY, NAN),  fc(NAN, INFINITY)};

        cblas_cgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 2, fc(1.25F, -0.5F), a, 2, 4LL, b, 2, 4LL,
                                    fc(-0.5F, 0.25F), c, 2, 4LL, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 8, 0.0F), "batch_count zero");
    }
}

static void test_cblas_cgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cblas_cgemm3m_batch_strided: alpha zero scales each batch without requiring A or B");
    {
        float_complex c[8] = {fc(NAN, -0.0F),     fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN), fc(0.0F, -0.0F),         fc(-0.0F, 0.0F),
                              fc(INFINITY, NAN),  fc(NAN, INFINITY)};
        float_complex expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] = fc(-0.5F, 0.25F) * expected[index];
        }

        cblas_cgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 3, fc(0.0F, 0.0F), NULL, 2, 0LL, NULL, 3, 0LL,
                                    fc(-0.5F, 0.25F), c, 2, 4LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 8, 0.0F), "alpha zero null inputs");
    }
}

static void test_cblas_cgemm3m_batch_strided_k_zero_scales_output_by_beta(void) {
    TEST_CASE("cblas_cgemm3m_batch_strided: k=0 scales each batch by beta");
    {
        float_complex a[7] = {fc(1.0F, 0.5F), fc(NAN, NAN), fc(NAN, NAN), fc(NAN, NAN),
                              fc(NAN, NAN),   fc(NAN, NAN), fc(NAN, NAN)};
        float_complex b[12] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(NAN, NAN),    fc(NAN, NAN),
                               fc(NAN, NAN),     fc(NAN, NAN),    fc(-2.0F, 0.5F), fc(0.75F, -1.0F),
                               fc(NAN, NAN),     fc(NAN, NAN),    fc(NAN, NAN),    fc(NAN, NAN)};
        float_complex c[12] = {fc(NAN, -0.0F),     fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                               fc(-INFINITY, NAN), fc(NAN, -INFINITY),      fc(INFINITY, NAN),
                               fc(0.0F, -0.0F),    fc(-0.0F, 0.0F),         fc(INFINITY, NAN),
                               fc(NAN, INFINITY),  fc(-INFINITY, 0.0F),     fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex expected[12];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 4; ++index) {
            expected[index] = fc(-0.5F, 0.25F) * expected[index];
            expected[6 + index] = fc(-0.5F, 0.25F) * expected[6 + index];
        }

        cblas_cgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 0, fc(1.25F, -0.5F), a, 2, 6LL, b, 2, 6LL,
                                    fc(-0.5F, 0.25F), c, 2, 6LL, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 12, 1.0e-5F), "k zero beta scale");
    }
}

static void test_cblas_cgemm3m_batch_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("cblas_cgemm3m_batch_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        float_complex a[12] = {fc(1.0F, 0.5F),    fc(-2.0F, 1.0F),     fc(0.5F, -1.5F),
                               fc(3.0F, 0.25F),   fc(NAN, -INFINITY),  fc(INFINITY, NAN),
                               fc(2.0F, -0.5F),   fc(1.5F, 0.75F),     fc(-1.0F, 2.0F),
                               fc(0.25F, -1.25F), fc(-INFINITY, 0.0F), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex b[12] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F),         fc(-1.5F, 0.75F),
                               fc(2.0F, -0.25F), fc(-INFINITY, NAN),      fc(NAN, -0.0F),
                               fc(-2.0F, 0.5F),  fc(0.75F, -1.0F),        fc(1.25F, 0.25F),
                               fc(-0.5F, 1.5F),  fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, FLT_TRUE_MIN)};
        float_complex c[12] = {fc(0.5F, -1.0F),   fc(1.5F, 0.25F),     fc(2.0F, -0.5F),
                               fc(-0.25F, 0.75F), fc(NAN, -INFINITY),  fc(INFINITY, NAN),
                               fc(-1.5F, 0.5F),   fc(0.25F, -2.0F),    fc(1.0F, 0.75F),
                               fc(-0.5F, -1.25F), fc(-INFINITY, 0.0F), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex expected[12];
        float_complex a_expected[12];
        float_complex b_expected[12];

        memcpy(expected, c, sizeof(c));
        memcpy(a_expected, a, sizeof(a));
        memcpy(b_expected, b, sizeof(b));
        expected_gemm_batch_c('N', 'N', 2, 2, 2, fc(0.75F, -0.25F), a, 2, b, 2, fc(-0.5F, 0.25F), c, 2, expected);
        expected_gemm_batch_c('N', 'N', 2, 2, 2, fc(0.75F, -0.25F), a + 6, 2, b + 6, 2, fc(-0.5F, 0.25F), c + 6, 2,
                              expected + 6);

        cblas_cgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'N', 'N', 2, 2, 2, fc(0.75F, -0.25F), a, 2, 6LL, b, 2, 6LL,
                                    fc(-0.5F, 0.25F), c, 2, 6LL, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(a, a_expected, 12, 0.0F), "A guards");
        ASSERT_TRUE(compare_complex_float_array_ieee(b, b_expected, 12, 0.0F), "B guards");
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 12, 1.0e-5F), "non-unit stride batches");
    }
}

static void test_cblas_cgemm3m_batch_strided_conjugate_transpose_matches_formula(void) {
    TEST_CASE("cblas_cgemm3m_batch_strided: conjugate-transpose batches match explicit formula");
    {
        float_complex a[8] = {fc(1.0F, 2.0F),   fc(-2.0F, 0.5F),  fc(0.5F, -1.5F), fc(3.0F, 0.25F),
                              fc(-1.0F, 1.25F), fc(2.0F, -0.75F), fc(0.75F, 1.5F), fc(-0.5F, -2.0F)};
        float_complex b[8] = {fc(0.25F, -1.5F), fc(2.0F, 0.5F),   fc(1.0F, -0.25F), fc(-0.5F, 1.0F),
                              fc(-2.0F, 0.75F), fc(1.25F, -0.5F), fc(1.5F, 0.25F),  fc(0.5F, -1.5F)};
        float_complex c[8] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),  fc(2.0F, -0.5F), fc(-0.25F, 0.75F),
                              fc(-1.5F, 0.5F), fc(0.25F, -2.0F), fc(1.0F, 0.75F), fc(-0.5F, -1.25F)};
        float_complex expected[8];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_c('C', 'N', 2, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.25F, 0.5F), c, 2, expected);
        expected_gemm_batch_c('C', 'N', 2, 2, 2, fc(1.25F, -0.5F), a + 4, 2, b + 4, 2, fc(-0.25F, 0.5F), c + 4, 2,
                              expected + 4);

        cblas_cgemm3m_batch_strided(CBLAS_ORDER_IGNORED, 'C', 'N', 2, 2, 2, fc(1.25F, -0.5F), a, 2, 4LL, b, 2, 4LL,
                                    fc(-0.25F, 0.5F), c, 2, 4LL, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 8, 1.0e-5F), "conjugate batches");
    }
}

int main(void) {
    srand(42);
    test_cblas_cgemm3m_batch_strided_batch_count_zero_quick_return();
    test_cblas_cgemm3m_batch_strided_alpha_zero_scales_c_without_input_batches();
    test_cblas_cgemm3m_batch_strided_k_zero_scales_output_by_beta();
    test_cblas_cgemm3m_batch_strided_non_unit_stride_matches_formula();
    test_cblas_cgemm3m_batch_strided_conjugate_transpose_matches_formula();
    print_test_summary("cblas_cgemm3m_batch_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
