#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122
};

static float_complex fc(float real, float imag) {
    return csetf(real, imag);
}

static float_complex syr2k_term1_f(const float_complex *a, int lda, const float_complex *b, int ldb, char trans,
                                   int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static float_complex syr2k_term2_f(const float_complex *a, int lda, const float_complex *b, int ldb, char trans,
                                   int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

static void assert_complex_close_f(float_complex actual, float_complex expected, float tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), tol, real_label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), tol, imag_label);
}

static void assert_triangle_close_f(const float_complex *actual, const float_complex *expected, int n, int ldc,
                                    char uplo, float tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * ldc)], expected[row + (col * n)], tol, label);
        }
    }
}

static void reconstruct_symmetric_f(const float_complex *stored, int n, int ldc, char uplo, float_complex *full) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if ((uplo == 'U' || uplo == 'u') ? (row <= col) : (row >= col)) {
                full[row + (col * n)] = stored[row + (col * ldc)];
            } else {
                full[row + (col * n)] = stored[col + (row * ldc)];
            }
        }
    }
}

static void expected_syr2k_f(char uplo, char trans, int n, int k, float_complex alpha, const float_complex *a, int lda,
                             const float_complex *b, int ldb, float_complex beta, const float_complex *c_in, int ldc,
                             float_complex *expected) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            float_complex sum = fc(0.0F, 0.0F);

            for (int index = 0; index < k; ++index) {
                sum += syr2k_term1_f(a, lda, b, ldb, trans, row, col, index);
                sum += syr2k_term2_f(a, lda, b, ldb, trans, row, col, index);
            }

            expected[row + (col * n)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_full_matrix_close_f(const float_complex *actual, const float_complex *expected, int n, float tol,
                                       const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_f(actual[row + (col * n)], expected[row + (col * n)], tol, label);
        }
    }
}

static void test_csyr2k_k_zero_scales_triangle_by_beta(void) {
    TEST_SUITE("CSYR2K basic");
    TEST_CASE("cblas_csyr2k: k=0 still scales stored triangle by beta");
    {
        float_complex a[1] = {fc(123.0F, -456.0F)};
        float_complex b[1] = {fc(-42.0F, 17.0F)};
        float_complex c[9] = {fc(NAN, -0.0F),          fc(9.0F, 9.0F),     fc(8.0F, -1.0F),
                              fc(INFINITY, -INFINITY), fc(-INFINITY, NAN), fc(7.0F, 2.0F),
                              fc(0.0F, -0.0F),         fc(1.0F, NAN),      fc(-INFINITY, INFINITY)};
        float_complex c_in[9];
        float_complex expected[9] = {0};
        float_complex expected_storage[9];

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('U', 'N', 3, 0, fc(2.0F, -1.0F), a, 3, b, 3, fc(-0.5F, 0.75F), c_in, 3, expected);
        memcpy(expected_storage, c_in, sizeof(c_in));
        expected_storage[0] = expected[0];
        expected_storage[3] = expected[3];
        expected_storage[4] = expected[4];
        expected_storage[6] = expected[6];
        expected_storage[7] = expected[7];
        expected_storage[8] = expected[8];

        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 0, fc(2.0F, -1.0F), a, 3, b, 3, fc(-0.5F, 0.75F),
                     c, 3);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, expected_storage, 9, 0.0F), "k zero beta scale");
    }
}

static void test_csyr2k_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_csyr2k: upper no-transpose matches explicit symmetric rank-2k update");
    {
        float_complex a[6] = {fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(0.25F, -0.75F),
                              fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(1.25F, 0.5F)};
        float_complex b[6] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F),
                              fc(1.0F, -2.0F),  fc(-1.5F, 1.0F),   fc(0.5F, 2.25F)};
        float_complex c[9] = {fc(0.5F, -0.5F), fc(1.0F, 1.5F),  fc(-2.0F, 0.25F), fc(0.75F, -1.25F), fc(-1.0F, 2.0F),
                              fc(2.0F, 2.5F),  fc(4.0F, -3.0F), fc(1.25F, 0.75F), fc(-0.25F, 1.5F)};
        float_complex c_in[9];
        float_complex expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('U', 'N', 3, 2, fc(1.25F, -0.5F), a, 3, b, 3, fc(-0.5F, 0.75F), c_in, 3, expected);
        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(1.25F, -0.5F), a, 3, b, 3, fc(-0.5F, 0.75F),
                     c, 3);
        assert_triangle_close_f(c, expected, 3, 3, 'U', 1.0e-5F, "upper no-trans");
    }
}

static void test_csyr2k_lower_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_csyr2k: lower transpose matches explicit symmetric rank-2k update");
    {
        float_complex a[6] = {fc(1.0F, -1.0F), fc(0.25F, 2.0F),  fc(-2.5F, 1.5F),
                              fc(3.0F, 0.5F),  fc(-1.0F, -0.5F), fc(0.75F, 2.25F)};
        float_complex b[6] = {fc(-1.5F, 0.25F), fc(2.0F, -1.0F),  fc(0.5F, 1.75F),
                              fc(1.25F, -0.5F), fc(-0.75F, 2.5F), fc(3.0F, -1.5F)};
        float_complex c[9] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F), fc(2.0F, 1.0F),   fc(-0.5F, 1.5F), fc(1.25F, -2.0F),
                              fc(0.0F, 0.5F),    fc(3.0F, -1.0F), fc(-2.0F, 0.25F), fc(0.5F, 1.75F)};
        float_complex c_in[9];
        float_complex expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_f('L', 'T', 3, 2, fc(0.75F, 0.25F), a, 2, b, 2, fc(0.5F, -0.25F), c_in, 3, expected);
        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, fc(0.75F, 0.25F), a, 2, b, 2, fc(0.5F, -0.25F), c,
                     3);
        assert_triangle_close_f(c, expected, 3, 3, 'L', 1.0e-5F, "lower trans");
    }
}

static void test_csyr2k_diagonal_imaginary_is_preserved(void) {
    TEST_CASE("cblas_csyr2k: diagonal imaginary parts are preserved for complex symmetric rank-2k updates");
    {
        float_complex a[4] = {fc(2.0F, 3.0F), fc(1.0F, -2.0F), fc(-0.5F, 1.5F), fc(4.0F, -5.0F)};
        float_complex b[4] = {fc(1.5F, -0.5F), fc(-1.0F, 0.75F), fc(2.25F, 1.25F), fc(-0.5F, -1.5F)};
        float_complex c_with_imag[4] = {fc(1.0F, 2.0F), fc(0.0F, 0.0F), fc(0.5F, -1.0F), fc(-2.0F, 3.0F)};
        float_complex c_without_imag[4] = {fc(1.0F, 0.0F), fc(0.0F, 0.0F), fc(0.5F, -1.0F), fc(-2.0F, 0.0F)};

        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, fc(1.0F, 0.0F), a, 2, b, 2, fc(1.0F, 0.0F),
                     c_with_imag, 2);
        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, fc(1.0F, 0.0F), a, 2, b, 2, fc(1.0F, 0.0F),
                     c_without_imag, 2);
        ASSERT_TRUE(fabsf(crealf(c_with_imag[0] - c_without_imag[0])) > 1.0e-4F ||
                        fabsf(cimagf(c_with_imag[0] - c_without_imag[0])) > 1.0e-4F,
                    "CSYR2K must preserve imaginary diagonal contributions");
        ASSERT_TRUE(fabsf(crealf(c_with_imag[3] - c_without_imag[3])) > 1.0e-4F ||
                        fabsf(cimagf(c_with_imag[3] - c_without_imag[3])) > 1.0e-4F,
                    "CSYR2K lower diagonal must preserve imaginary contributions");
    }
}

static void test_csyr2k_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_csyr2k: upper and lower storage produce the same symmetric matrix");
    {
        float_complex c_seed[9] = {fc(0.5F, -0.5F),  fc(0.75F, 1.25F), fc(3.0F, -0.75F),
                                   fc(0.75F, 1.25F), fc(-1.0F, 2.0F),  fc(1.5F, 0.25F),
                                   fc(3.0F, -0.75F), fc(1.5F, 0.25F),  fc(-0.25F, 1.5F)};
        float_complex c_upper[9];
        float_complex c_lower[9];
        float_complex a[6] = {fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(0.25F, -0.75F),
                              fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(1.25F, 0.5F)};
        float_complex b[6] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F),
                              fc(1.0F, -2.0F),  fc(-1.5F, 1.0F),   fc(0.5F, 2.25F)};
        float_complex full_upper[9];
        float_complex full_lower[9];

        memcpy(c_upper, c_seed, sizeof(c_seed));
        memcpy(c_lower, c_seed, sizeof(c_seed));
        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(1.0F, -0.25F), a, 3, b, 3, fc(0.5F, 0.25F),
                     c_upper, 3);
        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, fc(1.0F, -0.25F), a, 3, b, 3, fc(0.5F, 0.25F),
                     c_lower, 3);
        reconstruct_symmetric_f(c_upper, 3, 3, 'U', full_upper);
        reconstruct_symmetric_f(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_f(full_upper, full_lower, 3, 1.0e-5F, "upper lower equivalence");
    }
}

static void test_csyr2k_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_csyr2k: row-major upper/no-trans matches col-major lower/trans with swapped A/B");
    {
        float_complex a[6] = {fc(1.0F, -1.0F), fc(0.25F, 2.0F),  fc(-2.5F, 1.5F),
                              fc(3.0F, 0.5F),  fc(-1.0F, -0.5F), fc(0.75F, 2.25F)};
        float_complex b[6] = {fc(-1.5F, 0.25F), fc(2.0F, -1.0F),  fc(0.5F, 1.75F),
                              fc(1.25F, -0.5F), fc(-0.75F, 2.5F), fc(3.0F, -1.5F)};
        float_complex c_col[9] = {fc(0.25F, -0.75F), fc(-1.5F, 0.5F),  fc(2.0F, 1.0F),
                                  fc(-0.5F, 1.5F),   fc(1.25F, -2.0F), fc(0.0F, 0.5F),
                                  fc(3.0F, -1.0F),   fc(-2.0F, 0.25F), fc(0.5F, 1.75F)};
        float_complex c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, fc(0.75F, 0.25F), b, 2, a, 2, fc(0.5F, -0.25F),
                     c_col, 3);
        cblas_csyr2k(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, fc(0.75F, 0.25F), a, 2, b, 2, fc(0.5F, -0.25F),
                     c_row, 3);
        assert_triangle_close_f(c_row, c_col, 3, 3, 'L', 1.0e-5F, "row-major flip raw");
    }
}

static void test_csyr2k_zero_dimension_quick_return_leaves_triangle_unchanged(void) {
    TEST_CASE("cblas_csyr2k: zero dimension quick return leaves stored triangle unchanged");
    {
        float_complex a[1] = {fc(123.0F, -456.0F)};
        float_complex b[1] = {fc(-42.0F, 17.0F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(9.0F, 9.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(9.0F, 9.0F), fc(INFINITY, -INFINITY),
                                     fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 0, 2, fc(2.0F, -1.0F), a, 2, b, 2, fc(-0.5F, 0.75F),
                     c, 2);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0F), "zero dimension");
    }
}

static void test_csyr2k_invalid_ldc_leaves_triangle_unchanged(void) {
    TEST_CASE("cblas_csyr2k: invalid ldc leaves stored triangle unchanged");
    {
        float_complex a[4] = {fc(1.0F, 2.0F), fc(-1.5F, 0.5F), fc(0.25F, -0.75F), fc(2.5F, -1.0F)};
        float_complex b[4] = {fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(2.0F, 0.5F), fc(1.0F, -2.0F)};
        float_complex c[4] = {fc(NAN, -0.0F), fc(9.0F, 9.0F), fc(INFINITY, -INFINITY), fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};
        float_complex original[4] = {fc(NAN, -0.0F), fc(9.0F, 9.0F), fc(INFINITY, -INFINITY),
                                     fc(FLT_TRUE_MIN, -FLT_TRUE_MIN)};

        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, fc(1.25F, -0.5F), a, 2, b, 2, fc(-0.5F, 0.75F),
                     c, 0);
        ASSERT_TRUE(compare_complex_float_array_ieee(c, original, 4, 0.0F), "invalid ldc");
    }
}

static void test_csyr2k_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_csyr2k: offset submatrices with non-unit leading dimensions match expected");
    {
        int n = 2;
        int k = 2;
        int lda = 4;
        int ldb = 4;
        int ldc = 4;
        float_complex a_storage[10] = {fc(50.0F, 0.0F), fc(1.0F, 2.0F),  fc(-1.5F, 0.5F), fc(51.0F, 0.0F),
                                       fc(52.0F, 0.0F), fc(2.5F, -1.0F), fc(-0.5F, 3.0F), fc(53.0F, 0.0F),
                                       fc(54.0F, 0.0F), fc(55.0F, 0.0F)};
        float_complex b_storage[10] = {fc(60.0F, 0.0F), fc(-0.25F, 1.5F), fc(0.75F, -1.25F), fc(61.0F, 0.0F),
                                       fc(62.0F, 0.0F), fc(2.0F, 0.5F),   fc(1.0F, -2.0F),   fc(63.0F, 0.0F),
                                       fc(64.0F, 0.0F), fc(65.0F, 0.0F)};
        float_complex c_storage[10] = {fc(70.0F, 0.0F), fc(0.5F, -0.5F),   fc(71.0F, 0.0F), fc(72.0F, 0.0F),
                                       fc(73.0F, 0.0F), fc(0.75F, -1.25F), fc(-1.0F, 2.0F), fc(74.0F, 0.0F),
                                       fc(75.0F, 0.0F), fc(76.0F, 0.0F)};
        float_complex a_expected[10];
        float_complex b_expected[10];
        float_complex c_expected[10];
        float_complex expected[4] = {0};

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        expected_syr2k_f('U', 'N', n, k, fc(1.25F, -0.5F), &a_storage[1], lda, &b_storage[1], ldb, fc(-0.5F, 0.75F),
                         &c_storage[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_csyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, n, k, fc(1.25F, -0.5F), &a_storage[1], lda,
                     &b_storage[1], ldb, fc(-0.5F, 0.75F), &c_storage[1], ldc);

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
    test_csyr2k_k_zero_scales_triangle_by_beta();
    test_csyr2k_upper_no_trans_matches_explicit_formula();
    test_csyr2k_lower_trans_matches_explicit_formula();
    test_csyr2k_diagonal_imaginary_is_preserved();
    test_csyr2k_upper_and_lower_storage_agree();
    test_csyr2k_row_major_flip_matches_col_major();
    test_csyr2k_zero_dimension_quick_return_leaves_triangle_unchanged();
    test_csyr2k_invalid_ldc_leaves_triangle_unchanged();
    test_csyr2k_offset_submatrices_match_expected();
    print_test_summary("csyr2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
