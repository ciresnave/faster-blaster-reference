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

static double_complex hermitian_entry_d(const double_complex *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return zc(creal(a[row + (col * lda)]), 0.0);
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
    }

    return (row > col) ? a[row + (col * lda)] : conj(a[col + (row * lda)]);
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

static void expected_hemm_d(char side, char uplo, int m, int n, double_complex alpha, const double_complex *a, int lda,
                            const double_complex *b, int ldb, double_complex beta, const double_complex *c_in, int ldc,
                            double_complex *expected) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = zc(0.0, 0.0);

            if (left) {
                for (int k = 0; k < m; ++k) {
                    sum += hermitian_entry_d(a, lda, upper, row, k) * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    sum += b[row + (k * ldb)] * hermitian_entry_d(a, lda, upper, k, col);
                }
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void test_zhemm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("ZHEMM basic");
    TEST_CASE("cblas_zhemm: alpha zero reduces to beta scaling of C");
    {
        double_complex a[4] = {zc(4.0, 3.0), zc(0.0, 0.0), zc(2.0, -1.0), zc(5.0, 7.0)};
        double_complex c[4] = {zc(1.0, -2.0), zc(0.5, 3.0), zc(-1.5, 0.25), zc(2.0, -0.5)};
        double_complex original[4];
        double_complex expected[4];

        memcpy(original, c, sizeof(c));
        for (int idx = 0; idx < 4; ++idx) {
            expected[idx] = zc(-0.5, 0.75) * original[idx];
        }

        cblas_zhemm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, zc(0.0, 0.0), a, 2, original, 2, zc(-0.5, 0.75), c,
                    2);
        assert_matrix_close_d(c, expected, 2, 2, 2, 1.0e-12, "alpha zero beta scale");
    }
}

static void test_zhemm_left_upper_ignores_lower_garbage_and_diagonal_imaginary(void) {
    TEST_CASE("cblas_zhemm: left upper storage ignores lower garbage and diagonal imaginary parts");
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
        expected_hemm_d('L', 'U', 3, 2, zc(1.25, -0.5), a, 3, b, 3, zc(-0.75, 0.25), c_in, 3, expected);
        cblas_zhemm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, zc(1.25, -0.5), a, 3, b, 3, zc(-0.75, 0.25), c, 3);
        assert_matrix_close_d(c, expected, 3, 2, 3, 1.0e-12, "left upper explicit");
    }
}

static void test_zhemm_right_lower_matches_explicit_product(void) {
    TEST_CASE("cblas_zhemm: right lower storage matches explicit Hermitian product");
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
        expected_hemm_d('R', 'L', 2, 3, zc(-0.5, 1.0), a, 3, b, 2, zc(0.75, -0.25), c_in, 2, expected);
        cblas_zhemm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 3, zc(-0.5, 1.0), a, 3, b, 2, zc(0.75, -0.25), c, 2);
        assert_matrix_close_d(c, expected, 2, 3, 2, 1.0e-12, "right lower explicit");
    }
}

static void test_zhemm_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_zhemm: upper and lower storage produce the same result for the same Hermitian matrix");
    {
        double_complex upper[9] = {zc(3.0, 1.0),   zc(99.0, -5.0), zc(-50.0, 3.0), zc(1.5, -0.25), zc(4.0, 8.0),
                                   zc(25.0, 11.0), zc(-2.0, 0.5),  zc(0.75, 1.25), zc(6.0, -7.0)};
        double_complex lower[9] = {zc(3.0, -2.0),   zc(1.5, 0.25), zc(-2.0, -0.5), zc(-33.0, 4.0), zc(4.0, 9.0),
                                   zc(0.75, -1.25), zc(14.0, 2.0), zc(18.0, -1.0), zc(6.0, 5.0)};
        double_complex b[6] = {zc(1.0, 2.0),  zc(-1.5, 0.5), zc(0.25, -0.75),
                               zc(2.5, -1.0), zc(-0.5, 3.0), zc(1.25, 0.5)};
        double_complex c_upper[6] = {zc(0.5, -0.5),   zc(1.0, 1.5),  zc(-2.0, 0.25),
                                     zc(0.75, -1.25), zc(-1.0, 0.0), zc(2.0, 2.5)};
        double_complex c_lower[6];

        memcpy(c_lower, c_upper, sizeof(c_upper));
        cblas_zhemm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, zc(1.0, 0.0), upper, 3, b, 3, zc(0.5, 0.25),
                    c_upper, 3);
        cblas_zhemm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 3, 2, zc(1.0, 0.0), lower, 3, b, 3, zc(0.5, 0.25),
                    c_lower, 3);
        assert_matrix_close_d(c_upper, c_lower, 3, 2, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_zhemm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_zhemm: row-major left upper matches col-major right lower for square matrices");
    {
        double_complex a[4] = {zc(2.0, 9.0), zc(1.0, -2.0), zc(0.0, 0.0), zc(5.0, -4.0)};
        double_complex b_col[4] = {zc(1.0, -0.5), zc(2.0, 1.0), zc(-1.0, 3.0), zc(0.5, -2.5)};
        double_complex c_col[4] = {zc(0.25, 0.5), zc(-0.75, 1.25), zc(2.0, -1.0), zc(-1.5, 0.25)};
        double_complex b_row[4];
        double_complex c_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        memcpy(c_row, c_col, sizeof(c_col));
        cblas_zhemm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 2, zc(1.0, 0.0), a, 2, b_col, 2, zc(0.5, -0.25),
                    c_col, 2);
        cblas_zhemm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, zc(1.0, 0.0), a, 2, b_row, 2, zc(0.5, -0.25), c_row,
                    2);
        assert_matrix_close_d(c_row, c_col, 2, 2, 2, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_zhemm_alpha_zero_scales_c_by_beta();
    test_zhemm_left_upper_ignores_lower_garbage_and_diagonal_imaginary();
    test_zhemm_right_lower_matches_explicit_product();
    test_zhemm_upper_and_lower_storage_agree();
    test_zhemm_row_major_flip_matches_col_major();
    print_test_summary("zhemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
