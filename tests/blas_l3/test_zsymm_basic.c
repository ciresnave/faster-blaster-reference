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

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex symmetric_entry_d(const double_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row > col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_matrix_close_d(const double_complex *actual, const double_complex *expected, int m, int n, int lda,
                                  double tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_d(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void expected_symm_d(char side, char uplo, int m, int n, double_complex alpha, const double_complex *a, int lda,
                            const double_complex *b, int ldb, double_complex beta, const double_complex *c_in, int ldc,
                            double_complex *expected) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = zc(0.0, 0.0);

            if (left) {
                for (int k = 0; k < m; ++k) {
                    sum += symmetric_entry_d(a, lda, upper, row, k) * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    sum += b[row + (k * ldb)] * symmetric_entry_d(a, lda, upper, k, col);
                }
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void test_zsymm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("ZSYMM basic");
    TEST_CASE("cblas_zsymm: alpha zero reduces to beta scaling of C");
    {
        double_complex a[4] = {zc(4.0, 3.0), zc(0.0, 0.0), zc(2.0, -1.0), zc(5.0, 7.0)};
        double_complex b[4] = {zc(1.0, 1.0), zc(-2.0, 0.5), zc(0.5, -1.5), zc(3.0, 2.0)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0)};
        double_complex expected[4];

        (void)b;
        for (int idx = 0; idx < 4; ++idx) {
            expected[idx] = zc(-0.5, 0.75) * c[idx];
        }

        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, zc(0.0, 0.0), a, 2, b, 2, zc(-0.5, 0.75), c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "alpha zero beta scale");
    }
}

static void test_zsymm_left_upper_ignores_lower_garbage(void) {
    TEST_CASE("cblas_zsymm: left upper storage ignores lower triangle garbage");
    {
        double_complex a[9] = {zc(6.0, 9.0),  zc(50.0, -10.0), zc(-30.0, 20.0), zc(1.0, 2.0), zc(5.0, -7.0),
                               zc(11.0, 8.0), zc(-0.5, 1.5),   zc(2.0, -3.0),   zc(4.0, 12.0)};
        double_complex b[6] = {zc(1.0, 0.5),   zc(-2.0, 1.0), zc(0.75, -1.5),
                               zc(3.0, -0.25), zc(-1.0, 2.0), zc(2.5, 1.5)};
        double_complex c[6] = {zc(0.5, 0.75), zc(-1.0, 2.0),  zc(3.0, -1.0),
                               zc(2.0, 0.25), zc(-0.5, -1.5), zc(1.5, 0.5)};
        double_complex c_in[6];
        double_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_d('L', 'U', 3, 2, zc(1.25, -0.5), a, 3, b, 3, zc(-0.75, 0.25), c_in, 3, expected);
        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, zc(1.25, -0.5), a, 3, b, 3, zc(-0.75, 0.25), c, 3);
        assert_matrix_close_d(c, expected, 3, 2, 3, 1.0e-12, "left upper explicit");
    }
}

static void test_zsymm_diagonal_imaginary_is_preserved(void) {
    TEST_CASE("cblas_zsymm: diagonal imaginary parts are preserved for complex symmetric matrices");
    {
        double_complex a[4] = {zc(2.0, 3.0), zc(0.0, 0.0), zc(1.0, -2.0), zc(4.0, -5.0)};
        double_complex b[4] = {zc(1.0, 0.0), zc(0.0, 1.0), zc(2.0, -1.0), zc(-0.5, 3.0)};
        double_complex c_with_imag[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
        double_complex c_without_imag[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
        double_complex a_real_diag[4] = {zc(2.0, 0.0), zc(0.0, 0.0), zc(1.0, -2.0), zc(4.0, 0.0)};

        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 2, 2, zc(1.0, 0.0), a, 2, b, 2, zc(0.0, 0.0), c_with_imag,
                    2);
        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 2, 2, zc(1.0, 0.0), a_real_diag, 2, b, 2, zc(0.0, 0.0),
                    c_without_imag, 2);
        ASSERT_TRUE(fabs(creal(c_with_imag[0] - c_without_imag[0])) > 1.0e-12 ||
                        fabs(cimag(c_with_imag[0] - c_without_imag[0])) > 1.0e-12,
                    "ZSYMM must preserve imaginary diagonal contributions");
    }
}

static void test_zsymm_right_lower_matches_explicit_product(void) {
    TEST_CASE("cblas_zsymm: right lower storage matches explicit symmetric product");
    {
        double_complex a[9] = {zc(2.0, 4.0),   zc(1.0, -2.0),  zc(-0.5, 1.0),  zc(40.0, 8.0), zc(3.0, 6.0),
                               zc(2.5, -0.75), zc(-12.0, 7.0), zc(15.0, -9.0), zc(5.0, -3.0)};
        double_complex b[6] = {zc(1.0, -1.0), zc(0.25, 2.0),  zc(-2.5, 1.5),
                               zc(3.0, 0.5),  zc(-1.0, -0.5), zc(0.75, 2.25)};
        double_complex c[6] = {zc(0.25, -0.75), zc(-1.5, 0.5),  zc(2.0, 1.0),
                               zc(-0.5, 1.5),   zc(1.25, -2.0), zc(0.0, 0.5)};
        double_complex c_in[6];
        double_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_d('R', 'L', 2, 3, zc(-0.5, 1.0), a, 3, b, 2, zc(0.75, -0.25), c_in, 2, expected);
        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 3, zc(-0.5, 1.0), a, 3, b, 2, zc(0.75, -0.25), c, 2);
        assert_matrix_close_d(c, expected, 2, 3, 2, 1.0e-12, "right lower explicit");
    }
}

static void test_zsymm_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_zsymm: upper and lower storage produce the same result for the same symmetric matrix");
    {
        double_complex upper[9] = {zc(3.0, 1.0),   zc(99.0, -5.0), zc(-50.0, 3.0), zc(1.5, -0.25), zc(4.0, 8.0),
                                   zc(25.0, 11.0), zc(-2.0, 0.5),  zc(0.75, 1.25), zc(6.0, -7.0)};
        double_complex lower[9] = {zc(3.0, 1.0),   zc(1.5, -0.25), zc(-2.0, 0.5),  zc(-33.0, 4.0), zc(4.0, 8.0),
                                   zc(0.75, 1.25), zc(14.0, 2.0),  zc(18.0, -1.0), zc(6.0, -7.0)};
        double_complex b[6] = {zc(1.0, 2.0),  zc(-1.5, 0.5), zc(0.25, -0.75),
                               zc(2.5, -1.0), zc(-0.5, 3.0), zc(1.25, 0.5)};
        double_complex c_upper[6] = {zc(0.5, -0.5),   zc(1.0, 1.5),  zc(-2.0, 0.25),
                                     zc(0.75, -1.25), zc(-1.0, 0.0), zc(2.0, 2.5)};
        double_complex c_lower[6];

        memcpy(c_lower, c_upper, sizeof(c_upper));
        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, zc(1.0, 0.0), upper, 3, b, 3, zc(0.5, 0.25),
                    c_upper, 3);
        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 3, 2, zc(1.0, 0.0), lower, 3, b, 3, zc(0.5, 0.25),
                    c_lower, 3);
        assert_matrix_close_d(c_upper, c_lower, 3, 2, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_zsymm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_zsymm: row-major left upper matches col-major right lower for square matrices");
    {
        double_complex a[4] = {zc(2.0, 9.0), zc(1.0, -2.0), zc(0.0, 0.0), zc(5.0, -4.0)};
        double_complex b_col[4] = {zc(1.0, -0.5), zc(2.0, 1.0), zc(-1.0, 3.0), zc(0.5, -2.5)};
        double_complex c_col[4] = {zc(0.25, 0.5), zc(-0.75, 1.25), zc(2.0, -1.0), zc(-1.5, 0.25)};
        double_complex b_row[4];
        double_complex c_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        memcpy(c_row, c_col, sizeof(c_col));
        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 2, zc(1.0, 0.0), a, 2, b_col, 2, zc(0.5, -0.25),
                    c_col, 2);
        cblas_zsymm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, zc(1.0, 0.0), a, 2, b_row, 2, zc(0.5, -0.25), c_row,
                    2);
        assert_matrix_close_d(c_row, c_col, 2, 2, 2, 1.0e-12, "row-major flip");
    }
}

static void test_zsymm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_zsymm: zero dimension quick return leaves C unchanged");
    {
        double_complex a[4] = {zc(4.0, 3.0), zc(0.0, 0.0), zc(2.0, -1.0), zc(5.0, 7.0)};
        double_complex b[4] = {zc(1.0, 1.0), zc(-2.0, 0.5), zc(0.5, -1.5), zc(3.0, 2.0)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN)};

        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 0, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.5, 0.75), c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, original, 4, 0.0), "zero dimension");
    }
}

static void test_zsymm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_zsymm: invalid ldc leaves C unchanged");
    {
        double_complex a[4] = {zc(4.0, 3.0), zc(0.0, 0.0), zc(2.0, -1.0), zc(5.0, 7.0)};
        double_complex b[4] = {zc(1.0, 1.0), zc(-2.0, 0.5), zc(0.5, -1.5), zc(3.0, 2.0)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN)};

        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, zc(1.25, -0.5), a, 2, b, 2, zc(-0.5, 0.75), c, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, original, 4, 0.0), "invalid ldc");
    }
}

static void test_zsymm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_zsymm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int lda = 4;
        int ldb = 4;
        int ldc = 4;
        double_complex a_storage[10] = {zc(50.0, 0.0), zc(6.0, 9.0),  zc(51.0, -10.0), zc(52.0, 0.0), zc(53.0, 0.0),
                                        zc(1.0, 2.0),  zc(5.0, -7.0), zc(54.0, 0.0),   zc(55.0, 0.0), zc(56.0, 0.0)};
        double_complex b_storage[10] = {zc(60.0, 0.0),  zc(1.0, 0.5),   zc(-2.0, 1.0), zc(61.0, 0.0), zc(62.0, 0.0),
                                        zc(0.75, -1.5), zc(3.0, -0.25), zc(63.0, 0.0), zc(64.0, 0.0), zc(65.0, 0.0)};
        double_complex c_storage[10] = {zc(70.0, 0.0), zc(0.5, 0.75), zc(-1.0, 2.0), zc(71.0, 0.0), zc(72.0, 0.0),
                                        zc(3.0, -1.0), zc(2.0, 0.25), zc(73.0, 0.0), zc(74.0, 0.0), zc(75.0, 0.0)};
        double_complex a_expected[10];
        double_complex b_expected[10];
        double_complex c_expected[10];
        double_complex expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        expected_symm_d('L', 'U', m, n, zc(1.25, -0.5), &a_storage[1], lda, &b_storage[1], ldb, zc(-0.75, 0.25),
                        &c_storage[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_zsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, m, n, zc(1.25, -0.5), &a_storage[1], lda, &b_storage[1],
                    ldb, zc(-0.75, 0.25), &c_storage[1], ldc);

        ASSERT_TRUE(compare_complex_double_array_ieee(a_storage, a_expected, 10, 0.0),
                    "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(b_storage, b_expected, 10, 0.0),
                    "offset submatrix B storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(c_storage, c_expected, 10, 1.0e-12),
                    "offset submatrix C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_zsymm_alpha_zero_scales_c_by_beta();
    test_zsymm_left_upper_ignores_lower_garbage();
    test_zsymm_diagonal_imaginary_is_preserved();
    test_zsymm_right_lower_matches_explicit_product();
    test_zsymm_upper_and_lower_storage_agree();
    test_zsymm_row_major_flip_matches_col_major();
    test_zsymm_zero_dimension_quick_return_leaves_c_unchanged();
    test_zsymm_invalid_ldc_leaves_c_unchanged();
    test_zsymm_offset_submatrices_match_expected();
    print_test_summary("zsymm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
