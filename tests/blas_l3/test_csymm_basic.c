#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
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

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex symmetric_entry_f(const float_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row > col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_matrix_close_f(const float_complex *actual, const float_complex *expected, int m, int n, int lda,
                                  float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void expected_symm_f(char side, char uplo, int m, int n, float_complex alpha, const float_complex *a, int lda,
                            const float_complex *b, int ldb, float_complex beta, const float_complex *c_in, int ldc,
                            float_complex *expected) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            float_complex sum = fc(0.0F, 0.0F);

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

static void test_csymm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("CSYMM basic");
    TEST_CASE("cblas_csymm: alpha zero reduces to beta scaling of C");
    {
        float_complex a[4] = {fc(4.0F, 3.0F), fc(0.0F, 0.0F), fc(2.0F, -1.0F), fc(5.0F, 7.0F)};
        float_complex b[4] = {fc(1.0F, 1.0F), fc(-2.0F, 0.5F), fc(0.5F, -1.5F), fc(3.0F, 2.0F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(-INFINITY, NAN), fc(0.0F, -0.0F)};
        float_complex expected[4];

        (void)b;
        for (int idx = 0; idx < 4; ++idx) {
            expected[idx] = fc(-0.5F, 0.75F) * c[idx];
        }

        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, fc(0.0F, 0.0F), a, 2, b, 2, fc(-0.5F, 0.75F), c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected, 4, 0.0F), "alpha zero beta scale");
    }
}

static void test_csymm_left_upper_ignores_lower_garbage(void) {
    TEST_CASE("cblas_csymm: left upper storage ignores lower triangle garbage");
    {
        float_complex a[9] = {fc(6.0F, 9.0F),  fc(50.0F, -10.0F), fc(-30.0F, 20.0F), fc(1.0F, 2.0F), fc(5.0F, -7.0F),
                              fc(11.0F, 8.0F), fc(-0.5F, 1.5F),   fc(2.0F, -3.0F),   fc(4.0F, 12.0F)};
        float_complex b[6] = {fc(1.0F, 0.5F),   fc(-2.0F, 1.0F), fc(0.75F, -1.5F),
                              fc(3.0F, -0.25F), fc(-1.0F, 2.0F), fc(2.5F, 1.5F)};
        float_complex c[6] = {fc(0.5F, 0.75F), fc(-1.0F, 2.0F),  fc(3.0F, -1.0F),
                              fc(2.0F, 0.25F), fc(-0.5F, -1.5F), fc(1.5F, 0.5F)};
        float_complex c_in[6];
        float_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_f('L', 'U', 3, 2, fc(1.25F, -0.5F), a, 3, b, 3, fc(-0.75F, 0.25F), c_in, 3, expected);
        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, fc(1.25F, -0.5F), a, 3, b, 3, fc(-0.75F, 0.25F), c,
                    3);
        assert_matrix_close_f(c, expected, 3, 2, 3, 1.0e-5F, "left upper explicit");
    }
}

static void test_csymm_diagonal_imaginary_is_preserved(void) {
    TEST_CASE("cblas_csymm: diagonal imaginary parts are preserved for complex symmetric matrices");
    {
        float_complex a[4] = {fc(2.0F, 3.0F), fc(0.0F, 0.0F), fc(1.0F, -2.0F), fc(4.0F, -5.0F)};
        float_complex b[4] = {fc(1.0F, 0.0F), fc(0.0F, 1.0F), fc(2.0F, -1.0F), fc(-0.5F, 3.0F)};
        float_complex c_with_imag[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        float_complex c_without_imag[4] = {fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F), fc(0.0F, 0.0F)};
        float_complex a_real_diag[4] = {fc(2.0F, 0.0F), fc(0.0F, 0.0F), fc(1.0F, -2.0F), fc(4.0F, 0.0F)};

        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 2, 2, fc(1.0F, 0.0F), a, 2, b, 2, fc(0.0F, 0.0F),
                    c_with_imag, 2);
        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 2, 2, fc(1.0F, 0.0F), a_real_diag, 2, b, 2,
                    fc(0.0F, 0.0F), c_without_imag, 2);
        ASSERT_TRUE(fabsf(crealf(c_with_imag[0] - c_without_imag[0])) > 1.0e-4F ||
                        fabsf(cimagf(c_with_imag[0] - c_without_imag[0])) > 1.0e-4F,
                    "CSYMM must preserve imaginary diagonal contributions");
    }
}

static void test_csymm_right_lower_matches_explicit_product(void) {
    TEST_CASE("cblas_csymm: right lower storage matches explicit symmetric product");
    {
        float_complex a[9] = {fc(2.0F, 4.0F),   fc(1.0F, -2.0F),  fc(-0.5F, 1.0F),  fc(40.0F, 8.0F), fc(3.0F, 6.0F),
                              fc(2.5F, -0.75F), fc(-12.0F, 7.0F), fc(15.0F, -9.0F), fc(5.0F, -3.0F)};
        float_complex b[6] = {fc(1.0F, -1.0F), fc(0.25F, 2.0F),  fc(-2.5F, 1.5F),
                              fc(3.0F, 0.5F),  fc(-1.0F, -0.5F), fc(0.75F, 2.25F)};
        float_complex c[6] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F),  fc(2.0F, 1.0F),
                              fc(-0.5F, 1.5F),   fc(1.25F, -2.0F), fc(0.0F, 0.5F)};
        float_complex c_in[6];
        float_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_f('R', 'L', 2, 3, fc(-0.5F, 1.0F), a, 3, b, 2, fc(0.75F, -0.25F), c_in, 2, expected);
        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 3, fc(-0.5F, 1.0F), a, 3, b, 2, fc(0.75F, -0.25F), c,
                    2);
        assert_matrix_close_f(c, expected, 2, 3, 2, 1.0e-5F, "right lower explicit");
    }
}

static void test_csymm_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_csymm: upper and lower storage produce the same result for the same symmetric matrix");
    {
        float_complex upper[9] = {fc(3.0F, 1.0F),   fc(99.0F, -5.0F), fc(-50.0F, 3.0F),
                                  fc(1.5F, -0.25F), fc(4.0F, 8.0F),   fc(25.0F, 11.0F),
                                  fc(-2.0F, 0.5F),  fc(0.75F, 1.25F), fc(6.0F, -7.0F)};
        float_complex lower[9] = {fc(3.0F, 1.0F),   fc(1.5F, -0.25F), fc(-2.0F, 0.5F),
                                  fc(-33.0F, 4.0F), fc(4.0F, 8.0F),   fc(0.75F, 1.25F),
                                  fc(14.0F, 2.0F),  fc(18.0F, -1.0F), fc(6.0F, -7.0F)};
        float_complex b[6] = {fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(0.25F, -0.75F),
                              fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(1.25F, 0.5F)};
        float_complex c_upper[6] = {fc(0.5F, -0.5F),   fc(1.0F, 1.5F),  fc(-2.0F, 0.25F),
                                    fc(0.75F, -1.25F), fc(-1.0F, 0.0F), fc(2.0F, 2.5F)};
        float_complex c_lower[6];

        memcpy(c_lower, c_upper, sizeof(c_upper));
        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, fc(1.0F, 0.0F), upper, 3, b, 3, fc(0.5F, 0.25F),
                    c_upper, 3);
        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 3, 2, fc(1.0F, 0.0F), lower, 3, b, 3, fc(0.5F, 0.25F),
                    c_lower, 3);
        assert_matrix_close_f(c_upper, c_lower, 3, 2, 3, 1.0e-5F, "upper lower equivalence");
    }
}

static void test_csymm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_csymm: row-major left upper matches col-major right lower for square matrices");
    {
        float_complex a[4] = {fc(2.0F, 9.0F), fc(1.0F, -2.0F), fc(0.0F, 0.0F), fc(5.0F, -4.0F)};
        float_complex b_col[4] = {fc(1.0F, -0.5F), fc(2.0F, 1.0F), fc(-1.0F, 3.0F), fc(0.5F, -2.5F)};
        float_complex c_col[4] = {fc(0.25F, 0.5F), fc(-0.75F, 1.25F), fc(2.0F, -1.0F), fc(-1.5F, 0.25F)};
        float_complex b_row[4];
        float_complex c_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        memcpy(c_row, c_col, sizeof(c_col));
        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 2, fc(1.0F, 0.0F), a, 2, b_col, 2, fc(0.5F, -0.25F),
                    c_col, 2);
        cblas_csymm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, fc(1.0F, 0.0F), a, 2, b_row, 2, fc(0.5F, -0.25F),
                    c_row, 2);
        assert_matrix_close_f(c_row, c_col, 2, 2, 2, 1.0e-5F, "row-major flip");
    }
}

static void test_csymm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_csymm: zero dimension quick return leaves C unchanged");
    {
        float_complex a[4] = {fc(4.0F, 3.0F), fc(0.0F, 0.0F), fc(2.0F, -1.0F), fc(5.0F, 7.0F)};
        float_complex b[4] = {fc(1.0F, 1.0F), fc(-2.0F, 0.5F), fc(0.5F, -1.5F), fc(3.0F, 2.0F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN)};

        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 0, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.5F, 0.75F), c,
                    2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0F), "zero dimension");
    }
}

static void test_csymm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_csymm: invalid ldc leaves C unchanged");
    {
        float_complex a[4] = {fc(4.0F, 3.0F), fc(0.0F, 0.0F), fc(2.0F, -1.0F), fc(5.0F, 7.0F)};
        float_complex b[4] = {fc(1.0F, 1.0F), fc(-2.0F, 0.5F), fc(0.5F, -1.5F), fc(3.0F, 2.0F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                              fc(-INFINITY, NAN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN),
                                     fc(-INFINITY, NAN)};

        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.5F, 0.75F), c,
                    0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0F), "invalid ldc");
    }
}

static void test_csymm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_csymm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int ldb = 4;
        int ldc = 4;
        float_complex a_storage[10] = {fc(50.0F, 0.0F), fc(6.0F, 9.0F), fc(51.0F, -10.0F), fc(52.0F, 0.0F),
                                       fc(53.0F, 0.0F), fc(1.0F, 2.0F), fc(5.0F, -7.0F),   fc(54.0F, 0.0F),
                                       fc(55.0F, 0.0F), fc(56.0F, 0.0F)};
        float_complex b_storage[10] = {fc(60.0F, 0.0F), fc(1.0F, 0.5F),   fc(-2.0F, 1.0F),  fc(61.0F, 0.0F),
                                       fc(62.0F, 0.0F), fc(0.75F, -1.5F), fc(3.0F, -0.25F), fc(63.0F, 0.0F),
                                       fc(64.0F, 0.0F), fc(65.0F, 0.0F)};
        float_complex c_storage[10] = {fc(70.0F, 0.0F), fc(0.5F, 0.75F), fc(-1.0F, 2.0F), fc(71.0F, 0.0F),
                                       fc(72.0F, 0.0F), fc(3.0F, -1.0F), fc(2.0F, 0.25F), fc(73.0F, 0.0F),
                                       fc(74.0F, 0.0F), fc(75.0F, 0.0F)};
        float_complex a_expected[10];
        float_complex b_expected[10];
        float_complex c_expected[10];
        float_complex expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        expected_symm_f('L', 'U', m, n, fc(1.25F, -0.5F), &a_storage[1], lda, &b_storage[1], ldb, fc(-0.75F, 0.25F),
                        &c_storage[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_csymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, m, n, fc(1.25F, -0.5F), &a_storage[1], lda, &b_storage[1],
                    ldb, fc(-0.75F, 0.25F), &c_storage[1], ldc);

        ASSERT_TRUE(compare_complex_float_array_ieee(a_storage, a_expected, 10, 0.0F),
                    "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_complex_float_array_ieee(b_storage, b_expected, 10, 0.0F),
                    "offset submatrix B storage preserved");
        ASSERT_TRUE(compare_complex_float_array_ieee(c_storage, c_expected, 10, 1.0e-5F),
                    "offset submatrix C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_csymm_alpha_zero_scales_c_by_beta();
    test_csymm_left_upper_ignores_lower_garbage();
    test_csymm_diagonal_imaginary_is_preserved();
    test_csymm_right_lower_matches_explicit_product();
    test_csymm_upper_and_lower_storage_agree();
    test_csymm_row_major_flip_matches_col_major();
    test_csymm_zero_dimension_quick_return_leaves_c_unchanged();
    test_csymm_invalid_ldc_leaves_c_unchanged();
    test_csymm_offset_submatrices_match_expected();
    print_test_summary("csymm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
