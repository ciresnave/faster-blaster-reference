#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_NO_TRANS = 111,
    CBLAS_CONJ_TRANS = 113,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122
};

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex her2k_term1_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * conj(b[col + (index * ldb)]);
    }

    return conj(a[index + (row * lda)]) * b[index + (col * ldb)];
}

static double_complex her2k_term2_d(const double_complex *a, int lda, const double_complex *b, int ldb, char trans,
                                    int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * conj(a[col + (index * lda)]);
    }

    return conj(b[index + (row * ldb)]) * a[index + (col * lda)];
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

static void reconstruct_hermitian_d(const double_complex *stored, int n, int ldc, char uplo, double_complex *full) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            if (row == col) {
                full[row + (col * n)] = zc(creal(stored[row + (col * ldc)]), 0.0);
            } else if ((uplo == 'U' || uplo == 'u') ? (row < col) : (row > col)) {
                full[row + (col * n)] = stored[row + (col * ldc)];
            } else {
                full[row + (col * n)] = conj(stored[col + (row * ldc)]);
            }
        }
    }
}

static void expected_her2k_d(char uplo, char trans, int n, int k, double_complex alpha, const double_complex *a,
                             int lda, const double_complex *b, int ldb, double beta, const double_complex *c_in,
                             int ldc, double_complex *expected) {
    double_complex alpha_conj = conj(alpha);

    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double_complex sum = zc(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += alpha * her2k_term1_d(a, lda, b, ldb, trans, row, col, index);
                sum += alpha_conj * her2k_term2_d(a, lda, b, ldb, trans, row, col, index);
            }

            if (row == col) {
                double diagonal = creal(sum) + (beta * creal(c_in[row + (col * ldc)]));
                expected[row + (col * n)] = zc(diagonal, 0.0);
            } else {
                expected[row + (col * n)] = sum + (beta * c_in[row + (col * ldc)]);
            }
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

static void test_zher2k_alpha_zero_scales_triangle_and_real_diagonal(void) {
    TEST_SUITE("ZHER2K basic");
    TEST_CASE("cblas_zher2k: alpha zero scales stored triangle and makes diagonal real");
    {
        double_complex a[6] = {zc(1.0, 0.5),   zc(-2.0, 1.0), zc(0.75, -1.5),
                               zc(3.0, -0.25), zc(-1.0, 2.0), zc(2.5, 1.5)};
        double_complex b[6] = {zc(0.5, -1.0), zc(1.0, 1.5),   zc(-0.75, 0.25),
                               zc(2.0, -0.5), zc(1.25, -1.0), zc(-0.5, 2.0)};
        double_complex c[9] = {zc(NAN, -2.0), zc(9.0, 9.0), zc(8.0, -1.0),       zc(-0.0, 3.0),      zc(INFINITY, 0.25),
                               zc(7.0, 2.0),  zc(1.0, NAN), zc(-INFINITY, -0.0), zc(-INFINITY, -0.5)};
        double_complex c_in[9];
        double_complex expected[9] = {0};
        double_complex expected_storage[9];

        memcpy(c_in, c, sizeof(c));
        expected_her2k_d('U', 'N', 3, 2, zc(0.0, 0.0), a, 3, b, 3, -0.5, c_in, 3, expected);
        memcpy(expected_storage, c_in, sizeof(c_in));
        expected_storage[0] = expected[0];
        expected_storage[3] = expected[3];
        expected_storage[4] = expected[4];
        expected_storage[6] = expected[6];
        expected_storage[7] = expected[7];
        expected_storage[8] = expected[8];
        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(0.0, 0.0), a, 3, b, 3, -0.5, c, 3);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected_storage, 9, 0.0), "alpha zero beta scale");
    }
}

static void test_zher2k_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_zher2k: upper no-transpose matches explicit Hermitian rank-2k update");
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
        expected_her2k_d('U', 'N', 3, 2, zc(1.25, -0.5), a, 3, b, 3, -0.5, c_in, 3, expected);
        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(1.25, -0.5), a, 3, b, 3, -0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'U', 1.0e-12, "upper no-trans");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-14, "diag 0 real");
        ASSERT_EQ_DBL(cimag(c[4]), 0.0, 1.0e-14, "diag 1 real");
        ASSERT_EQ_DBL(cimag(c[8]), 0.0, 1.0e-14, "diag 2 real");
    }
}

static void test_zher2k_lower_conj_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_zher2k: lower conjugate-transpose matches explicit Hermitian rank-2k update");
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
        expected_her2k_d('L', 'C', 3, 2, zc(0.75, 0.25), a, 2, b, 2, 0.5, c_in, 3, expected);
        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 3, 2, zc(0.75, 0.25), a, 2, b, 2, 0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'L', 1.0e-12, "lower conj-trans");
        ASSERT_EQ_DBL(cimag(c[0]), 0.0, 1.0e-14, "diag 0 real lower");
        ASSERT_EQ_DBL(cimag(c[4]), 0.0, 1.0e-14, "diag 1 real lower");
        ASSERT_EQ_DBL(cimag(c[8]), 0.0, 1.0e-14, "diag 2 real lower");
    }
}

static void test_zher2k_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_zher2k: upper and lower storage produce the same Hermitian matrix");
    {
        double_complex c_seed[9] = {zc(0.5, -0.5), zc(0.75, 1.25), zc(3.0, -0.75), zc(0.75, -1.25), zc(-1.0, 2.0),
                                    zc(1.5, 0.25), zc(3.0, 0.75),  zc(1.5, -0.25), zc(-0.25, 1.5)};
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
        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(1.0, -0.25), a, 3, b, 3, 0.5, c_upper, 3);
        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, zc(1.0, -0.25), a, 3, b, 3, 0.5, c_lower, 3);
        reconstruct_hermitian_d(c_upper, 3, 3, 'U', full_upper);
        reconstruct_hermitian_d(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_d(full_upper, full_lower, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_zher2k_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_zher2k: row-major upper/no-trans matches col-major lower/conj-trans with swapped A/B");
    {
        double_complex a[6] = {zc(1.0, -1.0), zc(0.25, 2.0),  zc(-2.5, 1.5),
                               zc(3.0, 0.5),  zc(-1.0, -0.5), zc(0.75, 2.25)};
        double_complex b[6] = {zc(-1.5, 0.25), zc(2.0, -1.0),  zc(0.5, 1.75),
                               zc(1.25, -0.5), zc(-0.75, 2.5), zc(3.0, -1.5)};
        double_complex c_col[9] = {zc(0.25, -0.75), zc(-1.5, 0.5), zc(2.0, 1.0),   zc(-0.5, 1.5), zc(1.25, -2.0),
                                   zc(0.0, 0.5),    zc(3.0, -1.0), zc(-2.0, 0.25), zc(0.5, 1.75)};
        double_complex c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_CONJ_TRANS, 3, 2, zc(0.75, 0.25), b, 2, a, 2, 0.5, c_col, 3);
        cblas_zher2k(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, zc(0.75, 0.25), a, 2, b, 2, 0.5, c_row, 3);
        assert_triangle_close_d(c_row, c_col, 3, 3, 'L', 1.0e-12, "row-major flip raw");
        ASSERT_EQ_DBL(cimag(c_row[0]), 0.0, 1.0e-14, "row-major diag real");
    }
}

static void test_zher2k_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_zher2k: zero dimension quick return leaves C unchanged");
    {
        double_complex a[1] = {zc(11.0, -7.0)};
        double_complex b[1] = {zc(-3.0, 5.0)};
        double_complex c[4] = {zc(NAN, -0.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), zc(INFINITY, -INFINITY),
                               zc(-INFINITY, NAN)};
        double_complex expected[4] = {zc(NAN, -0.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), zc(INFINITY, -INFINITY),
                                      zc(-INFINITY, NAN)};

        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 0, 2, zc(1.25, -0.5), a, 1, b, 1, -0.5, c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "zero dimension");
    }
}

static void test_zher2k_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_zher2k: invalid ldc leaves C unchanged");
    {
        double_complex a[4] = {zc(1.0, 2.0), zc(-1.5, 0.5), zc(0.25, -0.75), zc(2.5, -1.0)};
        double_complex b[4] = {zc(-0.25, 1.5), zc(0.75, -1.25), zc(2.0, 0.5), zc(1.0, -2.0)};
        double_complex c[4] = {zc(NAN, -0.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), zc(INFINITY, -INFINITY),
                               zc(-INFINITY, NAN)};
        double_complex expected[4] = {zc(NAN, -0.0), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN), zc(INFINITY, -INFINITY),
                                      zc(-INFINITY, NAN)};

        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, zc(1.25, -0.5), a, 2, b, 2, -0.5, c, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 4, 0.0), "invalid ldc");
    }
}

static void test_zher2k_offset_triangle_matches_expected(void) {
    TEST_CASE("cblas_zher2k: embedded upper triangle with padded leading dimensions matches expected");
    {
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        double_complex alpha = zc(1.25, -0.5);
        double beta = -0.5;
        double_complex a_storage[8] = {zc(50.0, 0.0),   zc(1.0, 2.0),  zc(-1.5, 0.5), zc(41.0, 0.0),
                                       zc(0.25, -0.75), zc(2.5, -1.0), zc(42.0, 0.0), zc(51.0, 0.0)};
        double_complex b_storage[8] = {zc(60.0, 0.0), zc(-0.25, 1.5), zc(0.75, -1.25), zc(61.0, 0.0),
                                       zc(2.0, 0.5),  zc(1.0, -2.0),  zc(62.0, 0.0),   zc(63.0, 0.0)};
        double_complex c_storage[10] = {zc(70.0, 0.0), zc(0.5, -0.5), zc(71.0, 2.0), zc(72.0, 0.0), zc(73.0, 0.0),
                                        zc(-1.0, 2.0), zc(2.0, 1.5),  zc(74.0, 0.0), zc(75.0, 0.0), zc(76.0, 0.0)};
        double_complex a_expected[8];
        double_complex b_expected[8];
        double_complex c_expected[10];
        double_complex c_in[10];
        double_complex expected[4] = {0};

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        memcpy(c_in, c_storage, sizeof(c_storage));
        expected_her2k_d('U', 'N', n, k, alpha, &a_storage[1], lda, &b_storage[1], ldb, beta, &c_in[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_zher2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, n, k, alpha, &a_storage[1], lda, &b_storage[1], ldb,
                     beta, &c_storage[1], ldc);

        ASSERT_TRUE(compare_complex_double_array_ieee(a_storage, a_expected, 8, 0.0),
                    "embedded upper A storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(b_storage, b_expected, 8, 0.0),
                    "embedded upper B storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(c_storage, c_expected, 10, 1.0e-12),
                    "embedded upper C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_zher2k_alpha_zero_scales_triangle_and_real_diagonal();
    test_zher2k_upper_no_trans_matches_explicit_formula();
    test_zher2k_lower_conj_trans_matches_explicit_formula();
    test_zher2k_upper_and_lower_storage_agree();
    test_zher2k_row_major_flip_matches_col_major();
    test_zher2k_zero_dimension_quick_return_leaves_c_unchanged();
    test_zher2k_invalid_ldc_leaves_c_unchanged();
    test_zher2k_offset_triangle_matches_expected();
    print_test_summary("zher2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
