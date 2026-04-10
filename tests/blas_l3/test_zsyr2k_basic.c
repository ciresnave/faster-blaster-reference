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

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex syr2k_term1_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static double_complex syr2k_term2_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_triangle_close_d(const double_complex *actual, const double_complex *expected, int n, int ldc,
                                    char uplo, double tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_d(actual[row + (col * ldc)], expected[row + (col * n)], tol, label);
        }
    }
}

static void reconstruct_symmetric_d(const double_complex *stored, int n, int ldc, char uplo, double_complex *full) {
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

static void expected_syr2k_d(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                             int lda, const double_complex *b, int ldb, double_complex beta, const double_complex *c_in,
                             int ldc, double_complex *expected) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double_complex sum = zc(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += syr2k_term1_d(a, lda, b, ldb, trans, row, col, index);
                sum += syr2k_term2_d(a, lda, b, ldb, trans, row, col, index);
            }

            expected[row + (col * n)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_full_matrix_close_d(const double_complex *actual, const double_complex *expected, int n, double tol,
                                       const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_d(actual[row + (col * n)], expected[row + (col * n)], tol, label);
        }
    }
}

static void test_zsyr2k_k_zero_scales_triangle_by_beta(void) {
    TEST_SUITE("ZSYR2K basic");
    TEST_CASE("cblas_zsyr2k: k=0 still scales stored triangle by beta");
    {
        double_complex a[1] = {zc(123.0, -456.0)};
        double_complex b[1] = {zc(-42.0, 17.0)};
        double_complex c[9] = {zc(1.0, -2.0), zc(9.0, 9.0),  zc(8.0, -1.0), zc(0.5, 3.0), zc(-1.5, 0.25),
                               zc(7.0, 2.0),  zc(-6.0, 4.0), zc(3.5, -0.5), zc(2.0, -0.5)};
        double_complex expected[9] = {0};

        expected[0] = zc(1.0, -2.0) * zc(-0.5, 0.75);
        expected[1 + (1 * 3)] = zc(-1.5, 0.25) * zc(-0.5, 0.75);
        expected[2 + (2 * 3)] = zc(2.0, -0.5) * zc(-0.5, 0.75);
        expected[0 + (1 * 3)] = zc(0.5, 3.0) * zc(-0.5, 0.75);
        expected[0 + (2 * 3)] = zc(-6.0, 4.0) * zc(-0.5, 0.75);
        expected[1 + (2 * 3)] = zc(3.5, -0.5) * zc(-0.5, 0.75);

        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 0, zc(2.0, -1.0), a, 3, b, 3, zc(-0.5, 0.75), c,
                     3);
        assert_triangle_close_d(c, expected, 3, 3, 'U', 1.0e-12, "k zero beta scale");
    }
}

static void test_zsyr2k_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_zsyr2k: upper no-transpose matches explicit symmetric rank-2k update");
    {
        double_complex a[6] = {zc(1.0, 2.0),  zc(-1.5, 0.5), zc(0.25, -0.75),
                               zc(2.5, -1.0), zc(-0.5, 3.0), zc(1.25, 0.5)};
        double_complex b[6] = {zc(-0.25, 1.5), zc(0.75, -1.25), zc(2.0, 0.5),
                               zc(1.0, -2.0),  zc(-1.5, 1.0),   zc(0.5, 2.25)};
        double_complex c[9] = {zc(0.5, -0.5), zc(1.0, 1.5),  zc(-2.0, 0.25), zc(0.75, -1.25), zc(-1.0, 2.0),
                               zc(2.0, 2.5),  zc(4.0, -3.0), zc(1.25, 0.75), zc(-0.25, 1.5)};
        double_complex c_in[9];
        double_complex expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_d('U', 'N', 3, 2, zc(1.25, -0.5), a, 3, b, 3, zc(-0.5, 0.75), c_in, 3, expected);
        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(1.25, -0.5), a, 3, b, 3, zc(-0.5, 0.75), c,
                     3);
        assert_triangle_close_d(c, expected, 3, 3, 'U', 1.0e-12, "upper no-trans");
    }
}

static void test_zsyr2k_lower_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_zsyr2k: lower transpose matches explicit symmetric rank-2k update");
    {
        double_complex a[6] = {zc(1.0, -1.0), zc(0.25, 2.0),  zc(-2.5, 1.5),
                               zc(3.0, 0.5),  zc(-1.0, -0.5), zc(0.75, 2.25)};
        double_complex b[6] = {zc(-1.5, 0.25), zc(2.0, -1.0),  zc(0.5, 1.75),
                               zc(1.25, -0.5), zc(-0.75, 2.5), zc(3.0, -1.5)};
        double_complex c[9] = {zc(0.25, -0.75), zc(-1.5, 0.5), zc(2.0, 1.0),   zc(-0.5, 1.5), zc(1.25, -2.0),
                               zc(0.0, 0.5),    zc(3.0, -1.0), zc(-2.0, 0.25), zc(0.5, 1.75)};
        double_complex c_in[9];
        double_complex expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_d('L', 'T', 3, 2, zc(0.75, 0.25), a, 2, b, 2, zc(0.5, -0.25), c_in, 3, expected);
        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, zc(0.75, 0.25), a, 2, b, 2, zc(0.5, -0.25), c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'L', 1.0e-12, "lower trans");
    }
}

static void test_zsyr2k_diagonal_imaginary_is_preserved(void) {
    TEST_CASE("cblas_zsyr2k: diagonal imaginary parts are preserved for complex symmetric rank-2k updates");
    {
        double_complex a[4] = {zc(2.0, 3.0), zc(1.0, -2.0), zc(-0.5, 1.5), zc(4.0, -5.0)};
        double_complex b[4] = {zc(1.5, -0.5), zc(-1.0, 0.75), zc(2.25, 1.25), zc(-0.5, -1.5)};
        double_complex c_with_imag[4] = {zc(1.0, 2.0), zc(0.0, 0.0), zc(0.5, -1.0), zc(-2.0, 3.0)};
        double_complex c_without_imag[4] = {zc(1.0, 0.0), zc(0.0, 0.0), zc(0.5, -1.0), zc(-2.0, 0.0)};

        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, zc(1.0, 0.0), a, 2, b, 2, zc(1.0, 0.0),
                     c_with_imag, 2);
        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, zc(1.0, 0.0), a, 2, b, 2, zc(1.0, 0.0),
                     c_without_imag, 2);
        ASSERT_TRUE(fabs(creal(c_with_imag[0] - c_without_imag[0])) > 1.0e-12 ||
                        fabs(cimag(c_with_imag[0] - c_without_imag[0])) > 1.0e-12,
                    "ZSYR2K must preserve imaginary diagonal contributions");
        ASSERT_TRUE(fabs(creal(c_with_imag[3] - c_without_imag[3])) > 1.0e-12 ||
                        fabs(cimag(c_with_imag[3] - c_without_imag[3])) > 1.0e-12,
                    "ZSYR2K lower diagonal must preserve imaginary contributions");
    }
}

static void test_zsyr2k_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_zsyr2k: upper and lower storage produce the same symmetric matrix");
    {
        double_complex c_seed[9] = {zc(0.5, -0.5), zc(0.75, 1.25), zc(3.0, -0.75), zc(0.75, 1.25), zc(-1.0, 2.0),
                                    zc(1.5, 0.25), zc(3.0, -0.75), zc(1.5, 0.25),  zc(-0.25, 1.5)};
        double_complex c_upper[9];
        double_complex c_lower[9];
        double_complex a[6] = {zc(1.0, 2.0),  zc(-1.5, 0.5), zc(0.25, -0.75),
                               zc(2.5, -1.0), zc(-0.5, 3.0), zc(1.25, 0.5)};
        double_complex b[6] = {zc(-0.25, 1.5), zc(0.75, -1.25), zc(2.0, 0.5),
                               zc(1.0, -2.0),  zc(-1.5, 1.0),   zc(0.5, 2.25)};
        double_complex full_upper[9];
        double_complex full_lower[9];

        memcpy(c_upper, c_seed, sizeof(c_seed));
        memcpy(c_lower, c_seed, sizeof(c_seed));
        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(1.0, -0.25), a, 3, b, 3, zc(0.5, 0.25),
                     c_upper, 3);
        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, zc(1.0, -0.25), a, 3, b, 3, zc(0.5, 0.25),
                     c_lower, 3);
        reconstruct_symmetric_d(c_upper, 3, 3, 'U', full_upper);
        reconstruct_symmetric_d(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_d(full_upper, full_lower, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_zsyr2k_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_zsyr2k: row-major upper/no-trans matches col-major lower/trans with swapped A/B");
    {
        double_complex a[6] = {zc(1.0, -1.0), zc(0.25, 2.0),  zc(-2.5, 1.5),
                               zc(3.0, 0.5),  zc(-1.0, -0.5), zc(0.75, 2.25)};
        double_complex b[6] = {zc(-1.5, 0.25), zc(2.0, -1.0),  zc(0.5, 1.75),
                               zc(1.25, -0.5), zc(-0.75, 2.5), zc(3.0, -1.5)};
        double_complex c_col[9] = {zc(0.25, -0.75), zc(-1.5, 0.5), zc(2.0, 1.0),   zc(-0.5, 1.5), zc(1.25, -2.0),
                                   zc(0.0, 0.5),    zc(3.0, -1.0), zc(-2.0, 0.25), zc(0.5, 1.75)};
        double_complex c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_zsyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, zc(0.75, 0.25), b, 2, a, 2, zc(0.5, -0.25), c_col,
                     3);
        cblas_zsyr2k(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(0.75, 0.25), a, 2, b, 2, zc(0.5, -0.25),
                     c_row, 3);
        assert_triangle_close_d(c_row, c_col, 3, 3, 'L', 1.0e-12, "row-major flip raw");
    }
}

int main(void) {
    srand(42);
    test_zsyr2k_k_zero_scales_triangle_by_beta();
    test_zsyr2k_upper_no_trans_matches_explicit_formula();
    test_zsyr2k_lower_trans_matches_explicit_formula();
    test_zsyr2k_diagonal_imaginary_is_preserved();
    test_zsyr2k_upper_and_lower_storage_agree();
    test_zsyr2k_row_major_flip_matches_col_major();
    print_test_summary("zsyr2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
