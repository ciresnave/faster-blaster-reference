#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112, CBLAS_CONJ_TRANS = 113 };

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex gemm_entry_f(const float_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conjf(matrix[col + (row * ld)]);
}

static void expected_gemm_f(char trans_a, char trans_b, int m, int n, int k, float_complex alpha,
                            const float_complex *a, int lda, const float_complex *b, int ldb, float_complex beta,
                            const float_complex *c_in, int ldc, float_complex *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float_complex sum = fc(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_f(a, lda, trans_a, row, index) * gemm_entry_f(b, ldb, trans_b, index, col);
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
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

static void assert_matrix_close_f(const float_complex *actual, const float_complex *expected, int m, int n, int ldc,
                                  float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * ldc)], expected[row + (col * m)], tol, label);
        }
    }
}

static void assert_row_major_matches_col_major_f(const float_complex *row_major, const float_complex *col_major, int m,
                                                 int n, int row_ld, int col_ld, float tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(row_major[(row * row_ld) + col], col_major[col + (row * col_ld)], tol, label);
        }
    }
}

static void test_cgemm_k_zero_scales_c_by_beta(void) {
    TEST_SUITE("CGEMM basic");
    TEST_CASE("cblas_cgemm: k=0 still scales C by beta");
    {
        float_complex a[1] = {fc(11.0F, -7.0F)};
        float_complex b[1] = {fc(-3.0F, 5.0F)};
        float_complex c[6] = {fc(NAN, -0.0F),  fc(INFINITY, -INFINITY), fc(-INFINITY, NAN),
                              fc(0.0F, -0.0F), fc(1.0F, NAN),           fc(-INFINITY, INFINITY)};
        float_complex expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = fc(-0.5F, 0.75F) * c[idx];
        }

        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 0, fc(2.0F, -1.0F), a, 3, b, 3,
                    fc(-0.5F, 0.75F), c, 3);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 6, 0.0F), "k zero beta scale");
    }
}

static void test_cgemm_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_cgemm: no-transpose path matches explicit matrix product");
    {
        float_complex a[6] = {fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(0.25F, -0.75F),
                              fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(1.25F, 0.5F)};
        float_complex b[4] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F), fc(1.0F, -2.0F)};
        float_complex c[6] = {fc(0.5F, -0.5F),   fc(1.0F, 1.5F),  fc(-2.0F, 0.25F),
                              fc(0.75F, -1.25F), fc(-1.0F, 2.0F), fc(2.0F, 2.5F)};
        float_complex c_in[6];
        float_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_f('N', 'N', 3, 2, 2, fc(1.25F, -0.5F), a, 3, b, 2, fc(-0.5F, 0.75F), c_in, 3, expected);
        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, fc(1.25F, -0.5F), a, 3, b, 2,
                    fc(-0.5F, 0.75F), c, 3);
        assert_matrix_close_f(c, expected, 3, 2, 3, 1.0e-5F, "no-trans explicit");
    }
}

static void test_cgemm_transpose_and_conjugate_transpose_match_formula(void) {
    TEST_CASE("cblas_cgemm: transpose and conjugate-transpose paths match explicit formula");
    {
        float_complex a[4] = {fc(1.0F, 2.0F), fc(-1.5F, 0.5F), fc(0.25F, -0.75F), fc(2.5F, -1.0F)};
        float_complex b[6] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F),
                              fc(1.0F, -2.0F),  fc(-1.5F, 1.0F),   fc(0.5F, 2.25F)};
        float_complex c[6] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F),  fc(2.0F, 1.0F),
                              fc(-0.5F, 1.5F),   fc(1.25F, -2.0F), fc(0.0F, 0.5F)};
        float_complex c_in[6];
        float_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_f('T', 'C', 2, 3, 2, fc(0.75F, 0.25F), a, 2, b, 3, fc(0.5F, -0.25F), c_in, 2, expected);
        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_CONJ_TRANS, 2, 3, 2, fc(0.75F, 0.25F), a, 2, b, 3,
                    fc(0.5F, -0.25F), c, 2);
        assert_matrix_close_f(c, expected, 2, 3, 2, 1.0e-5F, "transpose conjugate explicit");
    }
}

static void test_cgemm_conjugate_transpose_differs_from_transpose(void) {
    TEST_CASE("cblas_cgemm: conjugate-transpose is distinct from transpose");
    {
        float_complex a[4] = {fc(1.0F, 2.0F), fc(3.0F, -4.0F), fc(-2.0F, 1.0F), fc(0.5F, 3.0F)};
        float_complex b[4] = {fc(-1.0F, 0.25F), fc(2.0F, -0.5F), fc(1.5F, 2.5F), fc(-3.0F, 1.0F)};
        float_complex c_t[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        float_complex c_c[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};

        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.0F, 0.0F), a, 2, b, 2, fc(0.0F, 0.0F),
                    c_t, 2);
        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.0F, 0.0F), a, 2, b, 2,
                    fc(0.0F, 0.0F), c_c, 2);
        ASSERT_TRUE(fabsf(crealf(c_t[0] - c_c[0])) > 1.0e-4F || fabsf(cimagf(c_t[0] - c_c[0])) > 1.0e-4F,
                    "CGEMM transpose and conjugate-transpose must differ for complex inputs");
    }
}

static void test_cgemm_row_major_matches_col_major_transform(void) {
    TEST_CASE("cblas_cgemm: row-major wrapper matches transformed col-major call");
    {
        float_complex a[4] = {fc(1.0F, -1.0F), fc(0.25F, 2.0F), fc(-2.5F, 1.5F), fc(3.0F, 0.5F)};
        float_complex b[6] = {fc(-1.5F, 0.25F), fc(2.0F, -1.0F),  fc(0.5F, 1.75F),
                              fc(1.25F, -0.5F), fc(-0.75F, 2.5F), fc(3.0F, -1.5F)};
        float_complex c_col[6] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F),  fc(2.0F, 1.0F),
                                  fc(-0.5F, 1.5F),   fc(1.25F, -2.0F), fc(0.0F, 0.5F)};
        float_complex c_row[6];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, fc(0.75F, 0.25F), b, 3, a, 2,
                    fc(0.5F, -0.25F), c_col, 3);
        cblas_cgemm(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 3, 2, fc(0.75F, 0.25F), a, 2, b, 3,
                    fc(0.5F, -0.25F), c_row, 3);
        assert_row_major_matches_col_major_f(c_row, c_col, 2, 3, 3, 3, 1.0e-5F, "row-major transform");
    }
}

static void test_cgemm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_cgemm: zero dimension quick return leaves C unchanged");
    {
        float_complex a[1] = {fc(NAN, -INFINITY)};
        float_complex b[1] = {fc(INFINITY, NAN)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN)};

        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 0, 2, 3, fc(2.0F, -1.0F), a, 1, b, 1,
                    fc(-0.5F, 0.75F), c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0F), "zero dimension");
    }
}

static void test_cgemm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_cgemm: invalid ldc leaves C unchanged");
    {
        float_complex a[4] = {fc(1.0F, 0.5F), fc(-2.0F, 1.0F), fc(0.5F, -1.5F), fc(3.0F, 0.25F)};
        float_complex b[4] = {fc(0.25F, -0.5F), fc(1.0F, 1.25F), fc(-1.5F, 0.75F), fc(2.0F, -0.25F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN)};

        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2,
                    fc(-0.5F, 0.75F), c, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0F), "invalid ldc");
    }
}

static void test_cgemm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_cgemm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int k = 2;
        int lda = 4;
        int ldb = 5;
        int ldc = 4;
        float_complex a_storage[10] = {fc(50.0F, 0.0F), fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(51.0F, 0.0F),
                                       fc(52.0F, 0.0F), fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(53.0F, 0.0F),
                                       fc(54.0F, 0.0F), fc(55.0F, 0.0F)};
        float_complex b_storage[12] = {fc(60.0F, 0.0F), fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(61.0F, 0.0F),
                                       fc(62.0F, 0.0F), fc(63.0F, 0.0F),  fc(2.0F, 0.5F),    fc(1.0F, -2.0F),
                                       fc(64.0F, 0.0F), fc(65.0F, 0.0F),  fc(66.0F, 0.0F),   fc(67.0F, 0.0F)};
        float_complex c_storage[10] = {fc(70.0F, 0.0F), fc(0.5F, -0.5F),   fc(1.0F, 1.5F),  fc(71.0F, 0.0F),
                                       fc(72.0F, 0.0F), fc(0.75F, -1.25F), fc(-1.0F, 2.0F), fc(73.0F, 0.0F),
                                       fc(74.0F, 0.0F), fc(75.0F, 0.0F)};
        float_complex a_expected[10];
        float_complex b_expected[12];
        float_complex c_expected[10];
        float_complex expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        expected_gemm_f('N', 'N', m, n, k, fc(1.25F, -0.5F), &a_storage[1], lda, &b_storage[1], ldb, fc(-0.5F, 0.75F),
                        &c_storage[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_cgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, m, n, k, fc(1.25F, -0.5F), &a_storage[1], lda,
                    &b_storage[1], ldb, fc(-0.5F, 0.75F), &c_storage[1], ldc);

        ASSERT_TRUE(compare_complex_float_array_ieee(a_storage, a_expected, 10, 0.0F),
                    "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_complex_float_array_ieee(b_storage, b_expected, 12, 0.0F),
                    "offset submatrix B storage preserved");
        ASSERT_TRUE(compare_complex_float_array_ieee(c_storage, c_expected, 10, 1.0e-5F),
                    "offset submatrix C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_cgemm_k_zero_scales_c_by_beta();
    test_cgemm_no_trans_matches_explicit_formula();
    test_cgemm_transpose_and_conjugate_transpose_match_formula();
    test_cgemm_conjugate_transpose_differs_from_transpose();
    test_cgemm_row_major_matches_col_major_transform();
    test_cgemm_zero_dimension_quick_return_leaves_c_unchanged();
    test_cgemm_invalid_ldc_leaves_c_unchanged();
    test_cgemm_offset_submatrices_match_expected();
    print_test_summary("cgemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
