#include "../test_common.h"
#include <blas_reference.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112, CBLAS_CONJ_TRANS = 113 };

static double_complex zc(double real, double imag) {
    return cset(real, imag);
}

static double_complex gemm_entry_d(const double_complex *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    if (trans == 'T' || trans == 't') {
        return matrix[col + (row * ld)];
    }

    return conj(matrix[col + (row * ld)]);
}

static void expected_gemm_d(char trans_a, char trans_b, int m, int n, int k, double_complex alpha,
                            const double_complex *a, int lda, const double_complex *b, int ldb, double_complex beta,
                            const double_complex *c_in, int ldc, double_complex *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double_complex sum = zc(0.0, 0.0);

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_d(a, lda, trans_a, row, index) * gemm_entry_d(b, ldb, trans_b, index, col);
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_complex_close_d(double_complex actual, double_complex expected, double tol, const char *label) {
    char real_label[96];
    char imag_label[96];

    snprintf(real_label, sizeof(real_label), "%s real", label);
    snprintf(imag_label, sizeof(imag_label), "%s imag", label);
    ASSERT_EQ_DBL(creal(actual), creal(expected), tol, real_label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), tol, imag_label);
}

static void assert_matrix_close_d(const double_complex *actual, const double_complex *expected, int m, int n, int ldc,
                                  double tol, const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_d(actual[row + (col * ldc)], expected[row + (col * m)], tol, label);
        }
    }
}

static void assert_row_major_matches_col_major_d(const double_complex *row_major, const double_complex *col_major,
                                                 int m, int n, int row_ld, int col_ld, double tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            assert_complex_close_d(row_major[(row * row_ld) + col], col_major[col + (row * col_ld)], tol, label);
        }
    }
}

static void test_zgemm_k_zero_scales_c_by_beta(void) {
    TEST_SUITE("ZGEMM basic");
    TEST_CASE("cblas_zgemm: k=0 still scales C by beta");
    {
        double_complex a[1] = {zc(11.0, -7.0)};
        double_complex b[1] = {zc(-3.0, 5.0)};
        double_complex c[6] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(-INFINITY, NAN), zc(0.0, -0.0),
                               zc(1.0, NAN),  zc(-INFINITY, INFINITY)};
        double_complex expected[6];

        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = zc(-0.5, 0.75) * c[idx];
        }

        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 0, zc(2.0, -1.0), a, 3, b, 3, zc(-0.5, 0.75),
                    c, 3);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, expected, 6, 0.0), "k zero beta scale");
    }
}

static void test_zgemm_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_zgemm: no-transpose path matches explicit matrix product");
    {
        double_complex a[6] = {zc(1.0, 2.0),  zc(-1.5, 0.5), zc(0.25, -0.75),
                               zc(2.5, -1.0), zc(-0.5, 3.0), zc(1.25, 0.5)};
        double_complex b[4] = {zc(-0.25, 1.5), zc(0.75, -1.25), zc(2.0, 0.5), zc(1.0, -2.0)};
        double_complex c[6] = {zc(0.5, -0.5),   zc(1.0, 1.5),  zc(-2.0, 0.25),
                               zc(0.75, -1.25), zc(-1.0, 2.0), zc(2.0, 2.5)};
        double_complex c_in[6];
        double_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_d('N', 'N', 3, 2, 2, zc(1.25, -0.5), a, 3, b, 2, zc(-0.5, 0.75), c_in, 3, expected);
        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, zc(1.25, -0.5), a, 3, b, 2,
                    zc(-0.5, 0.75), c, 3);
        assert_matrix_close_d(c, expected, 3, 2, 3, 1.0e-12, "no-trans explicit");
    }
}

static void test_zgemm_transpose_and_conjugate_transpose_match_formula(void) {
    TEST_CASE("cblas_zgemm: transpose and conjugate-transpose paths match explicit formula");
    {
        double_complex a[4] = {zc(1.0, 2.0), zc(-1.5, 0.5), zc(0.25, -0.75), zc(2.5, -1.0)};
        double_complex b[6] = {zc(-0.25, 1.5), zc(0.75, -1.25), zc(2.0, 0.5),
                               zc(1.0, -2.0),  zc(-1.5, 1.0),   zc(0.5, 2.25)};
        double_complex c[6] = {zc(0.25, -0.75), zc(-1.5, 0.5),  zc(2.0, 1.0),
                               zc(-0.5, 1.5),   zc(1.25, -2.0), zc(0.0, 0.5)};
        double_complex c_in[6];
        double_complex expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_d('T', 'C', 2, 3, 2, zc(0.75, 0.25), a, 2, b, 3, zc(0.5, -0.25), c_in, 2, expected);
        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_CONJ_TRANS, 2, 3, 2, zc(0.75, 0.25), a, 2, b, 3, zc(0.5, -0.25),
                    c, 2);
        assert_matrix_close_d(c, expected, 2, 3, 2, 1.0e-12, "transpose conjugate explicit");
    }
}

static void test_zgemm_conjugate_transpose_differs_from_transpose(void) {
    TEST_CASE("cblas_zgemm: conjugate-transpose is distinct from transpose");
    {
        double_complex a[4] = {zc(1.0, 2.0), zc(3.0, -4.0), zc(-2.0, 1.0), zc(0.5, 3.0)};
        double_complex b[4] = {zc(-1.0, 0.25), zc(2.0, -0.5), zc(1.5, 2.5), zc(-3.0, 1.0)};
        double_complex c_t[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};
        double_complex c_c[4] = {zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0), zc(0.0, 0.0)};

        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_NO_TRANS, 2, 2, 2, zc(1.0, 0.0), a, 2, b, 2, zc(0.0, 0.0), c_t,
                    2);
        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_CONJ_TRANS, CBLAS_NO_TRANS, 2, 2, 2, zc(1.0, 0.0), a, 2, b, 2, zc(0.0, 0.0),
                    c_c, 2);
        ASSERT_TRUE(fabs(creal(c_t[0] - c_c[0])) > 1.0e-12 || fabs(cimag(c_t[0] - c_c[0])) > 1.0e-12,
                    "ZGEMM transpose and conjugate-transpose must differ for complex inputs");
    }
}

static void test_zgemm_row_major_matches_col_major_transform(void) {
    TEST_CASE("cblas_zgemm: row-major wrapper matches transformed col-major call");
    {
        double_complex a[4] = {zc(1.0, -1.0), zc(0.25, 2.0), zc(-2.5, 1.5), zc(3.0, 0.5)};
        double_complex b[6] = {zc(-1.5, 0.25), zc(2.0, -1.0),  zc(0.5, 1.75),
                               zc(1.25, -0.5), zc(-0.75, 2.5), zc(3.0, -1.5)};
        double_complex c_col[6] = {zc(0.25, -0.75), zc(-1.5, 0.5),  zc(2.0, 1.0),
                                   zc(-0.5, 1.5),   zc(1.25, -2.0), zc(0.0, 0.5)};
        double_complex c_row[6];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, zc(0.75, 0.25), b, 3, a, 2,
                    zc(0.5, -0.25), c_col, 3);
        cblas_zgemm(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 3, 2, zc(0.75, 0.25), a, 2, b, 3,
                    zc(0.5, -0.25), c_row, 3);
        assert_row_major_matches_col_major_d(c_row, c_col, 2, 3, 3, 3, 1.0e-12, "row-major transform");
    }
}

static void test_zgemm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_zgemm: zero dimension quick return leaves C unchanged");
    {
        double_complex a[1] = {zc(NAN, -INFINITY)};
        double_complex b[1] = {zc(INFINITY, NAN)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN)};

        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 0, 2, 3, zc(2.0, -1.0), a, 1, b, 1, zc(-0.5, 0.75),
                    c, 2);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, original, 4, 0.0), "zero dimension");
    }
}

static void test_zgemm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_zgemm: invalid ldc leaves C unchanged");
    {
        double_complex a[4] = {zc(1.0, 0.5), zc(-2.0, 1.0), zc(0.5, -1.5), zc(3.0, 0.25)};
        double_complex b[4] = {zc(0.25, -0.5), zc(1.0, 1.25), zc(-1.5, 0.75), zc(2.0, -0.25)};
        double_complex c[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                               zc(-INFINITY, NAN)};
        double_complex original[4] = {zc(NAN, -0.0), zc(INFINITY, -INFINITY), zc(DBL_TRUE_MIN, -DBL_TRUE_MIN),
                                      zc(-INFINITY, NAN)};

        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, zc(1.25, -0.5), a, 2, b, 2,
                    zc(-0.5, 0.75), c, 0);
        ASSERT_TRUE(compare_complex_double_array_ieee(c, original, 4, 0.0), "invalid ldc");
    }
}

static void test_zgemm_offset_submatrices_match_expected(void) {
    TEST_CASE("cblas_zgemm: offset submatrices with non-unit leading dimensions match expected");
    {
        int m = 2;
        int n = 2;
        int k = 2;
        int lda = 4;
        int ldb = 5;
        int ldc = 4;
        double_complex a_storage[10] = {zc(50.0, 0.0), zc(1.0, 2.0),  zc(-1.5, 0.5), zc(51.0, 0.0), zc(52.0, 0.0),
                                        zc(2.5, -1.0), zc(-0.5, 3.0), zc(53.0, 0.0), zc(54.0, 0.0), zc(55.0, 0.0)};
        double_complex b_storage[12] = {zc(60.0, 0.0), zc(-0.25, 1.5), zc(0.75, -1.25), zc(61.0, 0.0),
                                        zc(62.0, 0.0), zc(63.0, 0.0),  zc(2.0, 0.5),    zc(1.0, -2.0),
                                        zc(64.0, 0.0), zc(65.0, 0.0),  zc(66.0, 0.0),   zc(67.0, 0.0)};
        double_complex c_storage[10] = {zc(70.0, 0.0),   zc(0.5, -0.5), zc(1.0, 1.5),  zc(71.0, 0.0), zc(72.0, 0.0),
                                        zc(0.75, -1.25), zc(-1.0, 2.0), zc(73.0, 0.0), zc(74.0, 0.0), zc(75.0, 0.0)};
        double_complex a_expected[10];
        double_complex b_expected[12];
        double_complex c_expected[10];
        double_complex expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        expected_gemm_d('N', 'N', m, n, k, zc(1.25, -0.5), &a_storage[1], lda, &b_storage[1], ldb, zc(-0.5, 0.75),
                        &c_storage[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_zgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, m, n, k, zc(1.25, -0.5), &a_storage[1], lda,
                    &b_storage[1], ldb, zc(-0.5, 0.75), &c_storage[1], ldc);

        ASSERT_TRUE(compare_complex_double_array_ieee(a_storage, a_expected, 10, 0.0),
                    "offset submatrix A storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(b_storage, b_expected, 12, 0.0),
                    "offset submatrix B storage preserved");
        ASSERT_TRUE(compare_complex_double_array_ieee(c_storage, c_expected, 10, 1.0e-12),
                    "offset submatrix C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_zgemm_k_zero_scales_c_by_beta();
    test_zgemm_no_trans_matches_explicit_formula();
    test_zgemm_transpose_and_conjugate_transpose_match_formula();
    test_zgemm_conjugate_transpose_differs_from_transpose();
    test_zgemm_row_major_matches_col_major_transform();
    test_zgemm_zero_dimension_quick_return_leaves_c_unchanged();
    test_zgemm_invalid_ldc_leaves_c_unchanged();
    test_zgemm_offset_submatrices_match_expected();
    print_test_summary("zgemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
