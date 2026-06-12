/* Stronger coverage for cgemm_batch */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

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

static void assert_complex_close_c(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_matrix_close_c(const float_complex *actual, const float_complex *expected, int ldc, int m, int n,
                                  float tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_c(actual[matrix_index(ldc, row, col)], expected[matrix_index(ldc, row, col)], tol,
                                   label);
        }
    }
}

static void assert_buffer_unchanged_c(const float_complex *actual, const float_complex *expected, int length, float tol,
                                      const char *prefix) {
    for (int index = 0; index < length; ++index) {
        char label[96];
        snprintf(label, sizeof(label), "%s[%d]", prefix, index);
        assert_complex_close_c(actual[index], expected[index], tol, label);
    }
}

static void test_cgemm_batch_count_zero_quick_return(void) {
    TEST_SUITE("CGEMM_BATCH basic");
    TEST_CASE("cgemm_batch: batch_count=0 quick return leaves output unchanged");
    {
        float_complex a[4] = {fc(1.0F, 0.5F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float_complex b[4] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(-1.5F, 0.75F), fc(2.0F, -0.25F)};
        float_complex c[8] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),  fc(2.0F, -0.5F), fc(-0.25F, 0.75F),
                              fc(-1.5F, 0.5F), fc(0.25F, -2.0F), fc(1.0F, 0.75F), fc(-0.5F, -1.25F)};
        float_complex expected[8];

        memcpy(expected, c, sizeof(c));
        cgemm_batch('N', 'N', 2, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.5F, 0.25F), c, 2, 0);
        assert_buffer_unchanged_c(c, expected, 8, 1.0e-6F, "batch_count zero");
    }
}

static void test_cgemm_batch_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cgemm_batch: alpha zero scales each batch without requiring A or B");
    {
        float_complex c[8] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),  fc(2.0F, -0.5F), fc(-0.25F, 0.75F),
                              fc(-1.5F, 0.5F), fc(0.25F, -2.0F), fc(1.0F, 0.75F), fc(-0.5F, -1.25F)};
        float_complex expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] = fc(-0.5F, 0.25F) * expected[index];
        }

        cgemm_batch('N', 'N', 2, 2, 3, fc(0.0F, 0.0F), NULL, 2, NULL, 3, fc(-0.5F, 0.25F), c, 2, 2);
        assert_buffer_unchanged_c(c, expected, 8, 1.0e-5F, "alpha zero null inputs");
    }
}

static void test_cgemm_batch_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cgemm_batch: k=0 scales each batch without requiring A or B");
    {
        float_complex c[12] = {fc(0.5F, -1.0F),   fc(1.5F, 0.25F), fc(NAN, NAN),      fc(2.0F, -0.5F),
                               fc(-0.25F, 0.75F), fc(NAN, NAN),    fc(-1.5F, 0.5F),   fc(0.25F, -2.0F),
                               fc(NAN, NAN),      fc(1.0F, 0.75F), fc(-0.5F, -1.25F), fc(NAN, NAN)};
        float_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_c('N', 'N', 2, 2, 0, fc(1.25F, -0.5F), NULL, 0, NULL, 0, fc(-0.5F, 0.25F), c, 3, expected);
        expected_gemm_batch_c('N', 'N', 2, 2, 0, fc(1.25F, -0.5F), NULL, 0, NULL, 0, fc(-0.5F, 0.25F), c + 6, 3,
                              expected + 6);

        cgemm_batch('N', 'N', 2, 2, 0, fc(1.25F, -0.5F), NULL, 0, NULL, 0, fc(-0.5F, 0.25F), c, 3, 2);

        assert_matrix_close_c(c, expected, 3, 2, 2, 1.0e-5F, "k zero batch0");
        assert_matrix_close_c(c + 6, expected + 6, 3, 2, 2, 1.0e-5F, "k zero batch1");
        ASSERT_TRUE(isnan(crealf(c[2])) && isnan(cimagf(c[2])), "k zero batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(crealf(c[5])) && isnan(cimagf(c[5])), "k zero batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(crealf(c[8])) && isnan(cimagf(c[8])), "k zero batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(crealf(c[11])) && isnan(cimagf(c[11])), "k zero batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_cgemm_batch_padded_batches_match_formula(void) {
    TEST_CASE("cgemm_batch: padded batches match explicit formula and preserve NAN guards");
    {
        float_complex a[12] = {fc(1.0F, 0.5F),  fc(-2.0F, 1.0F), fc(NAN, NAN),      fc(0.5F, -1.5F),
                               fc(3.0F, 0.25F), fc(NAN, NAN),    fc(2.0F, -0.5F),   fc(1.5F, 0.75F),
                               fc(NAN, NAN),    fc(-1.0F, 2.0F), fc(0.25F, -1.25F), fc(NAN, NAN)};
        float_complex b[12] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F),  fc(NAN, NAN),    fc(-1.5F, 0.75F),
                               fc(2.0F, -0.25F), fc(NAN, NAN),     fc(-2.0F, 0.5F), fc(0.75F, -1.0F),
                               fc(NAN, NAN),     fc(1.25F, 0.25F), fc(-0.5F, 1.5F), fc(NAN, NAN)};
        float_complex c[12] = {fc(0.5F, -1.0F),   fc(1.5F, 0.25F), fc(NAN, NAN),      fc(2.0F, -0.5F),
                               fc(-0.25F, 0.75F), fc(NAN, NAN),    fc(-1.5F, 0.5F),   fc(0.25F, -2.0F),
                               fc(NAN, NAN),      fc(1.0F, 0.75F), fc(-0.5F, -1.25F), fc(NAN, NAN)};
        float_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_c('N', 'N', 2, 2, 2, fc(0.75F, -0.25F), a, 3, b, 3, fc(-0.5F, 0.25F), c, 3, expected);
        expected_gemm_batch_c('N', 'N', 2, 2, 2, fc(0.75F, -0.25F), a + 6, 3, b + 6, 3, fc(-0.5F, 0.25F), c + 6, 3,
                              expected + 6);

        cgemm_batch('N', 'N', 2, 2, 2, fc(0.75F, -0.25F), a, 3, b, 3, fc(-0.5F, 0.25F), c, 3, 2);

        assert_matrix_close_c(c, expected, 3, 2, 2, 1.0e-5F, "padded batch0");
        assert_matrix_close_c(c + 6, expected + 6, 3, 2, 2, 1.0e-5F, "padded batch1");
        ASSERT_TRUE(isnan(crealf(c[2])) && isnan(cimagf(c[2])), "batch0 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(crealf(c[5])) && isnan(cimagf(c[5])), "batch0 guard row 2 col 1 remains NAN");
        ASSERT_TRUE(isnan(crealf(c[8])) && isnan(cimagf(c[8])), "batch1 guard row 2 col 0 remains NAN");
        ASSERT_TRUE(isnan(crealf(c[11])) && isnan(cimagf(c[11])), "batch1 guard row 2 col 1 remains NAN");
    }
}

static void test_cgemm_batch_conjugate_transpose_matches_formula(void) {
    TEST_CASE("cgemm_batch: conjugate-transpose batches match explicit formula");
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

        cgemm_batch('C', 'N', 2, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.25F, 0.5F), c, 2, 2);

        assert_matrix_close_c(c, expected, 2, 2, 2, 1.0e-5F, "conjugate batch0");
        assert_matrix_close_c(c + 4, expected + 4, 2, 2, 2, 1.0e-5F, "conjugate batch1");
    }
}

int main(void) {
    srand(42);
    test_cgemm_batch_count_zero_quick_return();
    test_cgemm_batch_alpha_zero_scales_c_without_input_batches();
    test_cgemm_batch_k_zero_scales_c_without_input_batches();
    test_cgemm_batch_padded_batches_match_formula();
    test_cgemm_batch_conjugate_transpose_matches_formula();
    print_test_summary("cgemm_batch");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
