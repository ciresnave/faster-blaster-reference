#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum { CBLAS_ROW_MAJOR = 101, CBLAS_COL_MAJOR = 102, CBLAS_NO_TRANS = 111, CBLAS_TRANS = 112 };

static double gemm_entry_d(const double *matrix, int ld, char trans, int row, int col) {
    if (trans == 'N' || trans == 'n') {
        return matrix[row + (col * ld)];
    }

    return matrix[col + (row * ld)];
}

static void expected_gemm_d(char trans_a, char trans_b, int m, int n, int k, double alpha, const double *a, int lda,
                            const double *b, int ldb, double beta, const double *c_in, int ldc, double *expected) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;

            for (int index = 0; index < k; ++index) {
                sum += gemm_entry_d(a, lda, trans_a, row, index) * gemm_entry_d(b, ldb, trans_b, index, col);
            }

            expected[row + (col * m)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_matrix_close_d(const double *actual, const double *expected, int m, int n, int ldc, double tol,
                                  const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * ldc)], expected[row + (col * m)], tol, label);
        }
    }
}

static void assert_row_major_matches_col_major_d(const double *row_major, const double *col_major, int m, int n,
                                                 int row_ld, int col_ld, double tol, const char *prefix) {
    for (int row = 0; row < m; ++row) {
        for (int col = 0; col < n; ++col) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(row_major[(row * row_ld) + col], col_major[col + (row * col_ld)], tol, label);
        }
    }
}

static void test_dgemm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("DGEMM basic");
    TEST_CASE("cblas_dgemm: alpha zero still scales C by beta");
    {
        double a[6] = {1.0, 2.0, 3.0, 4.0, -1.0, 0.5};
        double b[4] = {5.0, 6.0, 7.0, 8.0};
        double c[6] = {NAN, -0.0, INFINITY, -INFINITY, 1.0, -1.0};
        double expected[6];

        (void)a;
        (void)b;
        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = -0.5 * c[idx];
        }

        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.0, a, 3, b, 2, -0.5, c, 3);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 6, 0.0), "alpha zero beta scale");
    }
}

static void test_dgemm_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_dgemm: no-transpose path matches explicit matrix product");
    {
        double a[6] = {1.0, -1.5, 0.25, 2.5, -0.5, 1.25};
        double b[4] = {-0.25, 0.75, 2.0, 1.0};
        double c[6] = {0.5, 1.0, -2.0, 0.75, -1.0, 2.0};
        double c_in[6];
        double expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_d('N', 'N', 3, 2, 2, 1.25, a, 3, b, 2, -0.5, c_in, 3, expected);
        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 1.25, a, 3, b, 2, -0.5, c, 3);
        assert_matrix_close_d(c, expected, 3, 2, 3, 1.0e-12, "no-trans explicit");
    }
}

static void test_dgemm_transpose_paths_match_formula(void) {
    TEST_CASE("cblas_dgemm: transpose paths match explicit formula");
    {
        double a[4] = {1.0, -1.5, 0.25, 2.5};
        double b[6] = {-0.25, 0.75, 2.0, 1.0, -1.5, 0.5};
        double c[6] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0};
        double c_in[6];
        double expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_gemm_d('T', 'T', 2, 3, 2, 0.75, a, 2, b, 3, 0.5, c_in, 2, expected);
        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_TRANS, CBLAS_TRANS, 2, 3, 2, 0.75, a, 2, b, 3, 0.5, c, 2);
        assert_matrix_close_d(c, expected, 2, 3, 2, 1.0e-12, "transpose explicit");
    }
}

static void test_dgemm_row_major_matches_col_major_transform(void) {
    TEST_CASE("cblas_dgemm: row-major wrapper matches transformed col-major call");
    {
        double a[4] = {1.0, 0.25, -2.5, 3.0};
        double b[6] = {-1.5, 2.0, 0.5, 1.25, -0.75, 3.0};
        double c_col[6] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0};
        double c_row[6];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.75, b, 3, a, 2, 0.5, c_col, 3);
        cblas_dgemm(CBLAS_ROW_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 3, 2, 0.75, a, 2, b, 3, 0.5, c_row, 3);
        assert_row_major_matches_col_major_d(c_row, c_col, 2, 3, 3, 3, 1.0e-12, "row-major transform");
    }
}

static void test_dgemm_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_dgemm: zero dimension quick return leaves C unchanged");
    {
        double a[1] = {1.0};
        double b[1] = {2.0};
        double c[4] = {NAN, -0.0, INFINITY, -INFINITY};
        double expected[4] = {NAN, -0.0, INFINITY, -INFINITY};

        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 0, 2, 2, 1.25, a, 1, b, 1, -0.5, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "zero dimension");
    }
}

static void test_dgemm_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_dgemm: invalid ldc leaves C unchanged");
    {
        double a[4] = {1.0, -2.0, 0.5, 3.0};
        double b[4] = {0.25, 1.0, -1.5, 2.0};
        double c[4] = {NAN, -0.0, INFINITY, -INFINITY};
        double expected[4] = {NAN, -0.0, INFINITY, -INFINITY};

        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 2, 2, 2, 1.25, a, 2, b, 2, -0.5, c, 0);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "invalid ldc");
    }
}

static void test_dgemm_embedded_submatrices_match_expected(void) {
    TEST_CASE("cblas_dgemm: embedded submatrices with padded leading dimensions match expected result");
    {
        int m = 2;
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldb = 3;
        int ldc = 4;
        double alpha = 1.25;
        double beta = -0.5;
        double a_storage[8] = {50.0, 1.0, -1.5, 41.0, 0.25, 2.5, 42.0, 51.0};
        double b_storage[8] = {60.0, -0.25, 0.75, 61.0, 2.0, 1.0, 62.0, 63.0};
        double c_storage[10] = {70.0, 0.5, 1.0, 71.0, 72.0, -2.0, 0.75, 73.0, 74.0, 75.0};
        double a_expected[8];
        double b_expected[8];
        double c_expected[10];
        double c_in[10];
        double expected[4];

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(b_expected, b_storage, sizeof(b_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        memcpy(c_in, c_storage, sizeof(c_storage));
        expected_gemm_d('N', 'N', m, n, k, alpha, &a_storage[1], lda, &b_storage[1], ldb, beta, &c_in[1], ldc,
                        expected);
        c_expected[1] = expected[0];
        c_expected[2] = expected[1];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, m, n, k, alpha, &a_storage[1], lda, &b_storage[1],
                    ldb, beta, &c_storage[1], ldc);

        ASSERT_TRUE(compare_double_array_ieee(a_storage, a_expected, 8, 0.0), "embedded A storage preserved");
        ASSERT_TRUE(compare_double_array_ieee(b_storage, b_expected, 8, 0.0), "embedded B storage preserved");
        ASSERT_TRUE(compare_double_array_ieee(c_storage, c_expected, 10, 1.0e-12),
                    "embedded C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_dgemm_alpha_zero_scales_c_by_beta();
    test_dgemm_no_trans_matches_explicit_formula();
    test_dgemm_transpose_paths_match_formula();
    test_dgemm_row_major_matches_col_major_transform();
    test_dgemm_zero_dimension_quick_return_leaves_c_unchanged();
    test_dgemm_invalid_ldc_leaves_c_unchanged();
    test_dgemm_embedded_submatrices_match_expected();
    print_test_summary("dgemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

