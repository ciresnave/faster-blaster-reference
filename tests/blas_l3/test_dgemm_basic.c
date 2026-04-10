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
        double c[6] = {1.0, 0.5, -1.5, 2.0, -0.75, 3.0};
        double expected[6];

        (void)a;
        (void)b;
        for (int idx = 0; idx < 6; ++idx) {
            expected[idx] = -0.5 * c[idx];
        }

        cblas_dgemm(CBLAS_COL_MAJOR, CBLAS_NO_TRANS, CBLAS_NO_TRANS, 3, 2, 2, 0.0, a, 3, b, 2, -0.5, c, 3);
        assert_matrix_close_d(c, expected, 3, 2, 3, 1.0e-12, "alpha zero beta scale");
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

int main(void) {
    srand(42);
    test_dgemm_alpha_zero_scales_c_by_beta();
    test_dgemm_no_trans_matches_explicit_formula();
    test_dgemm_transpose_paths_match_formula();
    test_dgemm_row_major_matches_col_major_transform();
    print_test_summary("dgemm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

