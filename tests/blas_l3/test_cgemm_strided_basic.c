#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_CONJ_TRANS = 113,
};

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static int matrix_index(int layout, int ld, int row, int col) {
    return (layout == CBLAS_ROW_MAJOR) ? ((row * ld) + col) : (row + (col * ld));
}

static float_complex gemm_entry_f(const float_complex *matrix, int layout, int ld, int trans, int row, int col) {
    if (trans == CBLAS_NO_TRANS) {
        return matrix[matrix_index(layout, ld, row, col)];
    }
    if (trans == CBLAS_TRANS) {
        if (layout == CBLAS_ROW_MAJOR) {
            return matrix[(col * ld) + row];
        }

        return matrix[col + (row * ld)];
    }

    if (layout == CBLAS_ROW_MAJOR) {
        return conjf(matrix[(col * ld) + row]);
    }

    return conjf(matrix[col + (row * ld)]);
}

static void expected_gemm_batch_f(int layout, int trans_a, int trans_b, int m, int n, int k, float_complex alpha,
                                  const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta,
                                  const float_complex *c_in, int ldc, float_complex *expected) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            float_complex sum = fc(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, layout, lda, trans_a, row, index) *
                       gemm_entry_f(b, layout, ldb, trans_b, index, col);
            }

            expected[matrix_index(layout, ldc, row, col)] =
                (alpha * sum) + (beta * c_in[matrix_index(layout, ldc, row, col)]);
        }
    }
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_matrix_close_f(const float_complex *actual, const float_complex *expected, int layout, int ldc,
                                  int m, int n, float tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[matrix_index(layout, ldc, row, col)],
                                   expected[matrix_index(layout, ldc, row, col)], tol, label);
        }
    }
}

static void test_cgemm_strided_batch_count_zero_quick_return(void) {
    TEST_SUITE("CGEMM_STRIDED basic");
    TEST_CASE("cgemm_strided: batch_count=0 quick return leaves output unchanged");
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

        cgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.25F, -0.5F), a, 2, 4LL, b, 2, 4LL,
                      fc(-0.5F, 0.25F), c, 2, 4LL, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 8, 0.0F), "batch_count zero");
    }
}

static void test_cgemm_strided_alpha_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cgemm_strided: alpha zero scales each batch without requiring A or B");
    {
        float_complex c[8] = {fc(NAN, -0.0F),     fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN), fc(0.0F, -0.0F),         fc(-0.0F, 0.0F),
                              fc(INFINITY, NAN),  fc(NAN, INFINITY)};
        float_complex expected[8];

        memcpy(expected, c, sizeof(c));
        for (int index = 0; index < 8; ++index) {
            expected[index] = fc(-0.5F, 0.25F) * expected[index];
        }

        cgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 3, fc(0.0F, 0.0F), NULL, 0, 0LL, NULL, 0,
                      0LL, fc(-0.5F, 0.25F), c, 2, 4LL, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 8, 0.0F), "alpha zero null inputs");
    }
}

static void test_cgemm_strided_k_zero_scales_c_without_input_batches(void) {
    TEST_CASE("cgemm_strided: k=0 scales each batch without requiring A or B");
    {
        float_complex c[12] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),   fc(2.0F, -0.5F), fc(-0.25F, 0.75F),
                               fc(NAN, NAN),    fc(NAN, NAN),      fc(-1.5F, 0.5F), fc(0.25F, -2.0F),
                               fc(1.0F, 0.75F), fc(-0.5F, -1.25F), fc(NAN, NAN),    fc(NAN, NAN)};
        float_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, fc(1.25F, -0.5F), NULL, 0, NULL,
                              0, fc(-0.5F, 0.25F), c, 2, expected);
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, fc(1.25F, -0.5F), NULL, 0, NULL,
                              0, fc(-0.5F, 0.25F), c + 6, 2, expected + 6);

        cgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 0, fc(1.25F, -0.5F), NULL, 0, 0LL, NULL, 0,
                      0LL, fc(-0.5F, 0.25F), c, 2, 6LL, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 12, 0.0F), "k zero full buffer");
    }
}

static void test_cgemm_strided_non_unit_stride_matches_formula(void) {
    TEST_CASE("cgemm_strided: non-unit stride batches match explicit formula and preserve NAN guards");
    {
        float_complex a[12] = {fc(1.0F, 0.5F),  fc(-2.0F, 1.0F),   fc(0.5F, -1.5F), fc(3.0F, 0.25F),
                               fc(NAN, NAN),    fc(NAN, NAN),      fc(2.0F, -0.5F), fc(1.5F, 0.75F),
                               fc(-1.0F, 2.0F), fc(0.25F, -1.25F), fc(NAN, NAN),    fc(NAN, NAN)};
        float_complex b[12] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(-1.5F, 0.75F), fc(2.0F, -0.25F),
                               fc(NAN, NAN),     fc(NAN, NAN),    fc(-2.0F, 0.5F),  fc(0.75F, -1.0F),
                               fc(1.25F, 0.25F), fc(-0.5F, 1.5F), fc(NAN, NAN),     fc(NAN, NAN)};
        float_complex c[12] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),   fc(2.0F, -0.5F), fc(-0.25F, 0.75F),
                               fc(NAN, NAN),    fc(NAN, NAN),      fc(-1.5F, 0.5F), fc(0.25F, -2.0F),
                               fc(1.0F, 0.75F), fc(-0.5F, -1.25F), fc(NAN, NAN),    fc(NAN, NAN)};
        float_complex expected[12];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(0.75F, -0.25F), a, 2, b, 2,
                              fc(-0.5F, 0.25F), c, 2, expected);
        expected_gemm_batch_f(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(0.75F, -0.25F), a + 6, 2,
                              b + 6, 2, fc(-0.5F, 0.25F), c + 6, 2, expected + 6);

        cgemm_strided(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(0.75F, -0.25F), a, 2, 6LL, b, 2, 6LL,
                      fc(-0.5F, 0.25F), c, 2, 6LL, 2);

        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 12, 1.0e-5F), "non-unit stride full buffer");
    }
}

static void test_cgemm_strided_row_major_conjugate_transpose_matches_formula(void) {
    TEST_CASE("cgemm_strided: row-major conjugate-transpose batches match explicit formula");
    {
        float_complex a[8] = {fc(1.0F, 2.0F),   fc(-2.0F, 0.5F),  fc(0.5F, -1.5F), fc(3.0F, 0.25F),
                              fc(-1.0F, 1.25F), fc(2.0F, -0.75F), fc(0.75F, 1.5F), fc(-0.5F, -2.0F)};
        float_complex b[8] = {fc(0.25F, -1.5F), fc(2.0F, 0.5F),   fc(1.0F, -0.25F), fc(-0.5F, 1.0F),
                              fc(-2.0F, 0.75F), fc(1.25F, -0.5F), fc(1.5F, 0.25F),  fc(0.5F, -1.5F)};
        float_complex c[8] = {fc(0.5F, -1.0F), fc(1.5F, 0.25F),  fc(2.0F, -0.5F), fc(-0.25F, 0.75F),
                              fc(-1.5F, 0.5F), fc(0.25F, -2.0F), fc(1.0F, 0.75F), fc(-0.5F, -1.25F)};
        float_complex expected[8];

        memcpy(expected, c, sizeof(c));
        expected_gemm_batch_f(CBLAS_ROW_MAJOR, CBLAS_CONJ_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2,
                              fc(-0.25F, 0.5F), c, 2, expected);
        expected_gemm_batch_f(CBLAS_ROW_MAJOR, CBLAS_CONJ_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.25F, -0.5F), a + 4, 2,
                              b + 4, 2, fc(-0.25F, 0.5F), c + 4, 2, expected + 4);

        cgemm_strided(CBLAS_ROW_MAJOR, CBLAS_CONJ_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.25F, -0.5F), a, 2, 4LL, b, 2,
                      4LL, fc(-0.25F, 0.5F), c, 2, 4LL, 2);

        assert_matrix_close_f(c, expected, CBLAS_ROW_MAJOR, 2, 2, 2, 1.0e-5F, "row-major conjugate batch0");
        assert_matrix_close_f(c + 4, expected + 4, CBLAS_ROW_MAJOR, 2, 2, 2, 1.0e-5F, "row-major conjugate batch1");
    }
}

int main(void) {
    srand(42);
    test_cgemm_strided_batch_count_zero_quick_return();
    test_cgemm_strided_alpha_zero_scales_c_without_input_batches();
    test_cgemm_strided_k_zero_scales_c_without_input_batches();
    test_cgemm_strided_non_unit_stride_matches_formula();
    test_cgemm_strided_row_major_conjugate_transpose_matches_formula();
    print_test_summary("cgemm_strided");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
