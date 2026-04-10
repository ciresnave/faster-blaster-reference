#include "../test_common.h"
#include <blas_reference.h>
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

static double symmetric_entry_d(const double *a, int lda, int upper, int row, int col) {
    if (row == col) {
        return a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : a[col + (row * lda)];
    }

    return (row > col) ? a[row + (col * lda)] : a[col + (row * lda)];
}

static void assert_matrix_close_d(const double *actual, const double *expected, int m, int n, int lda, double tol,
                                  const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * lda)], expected[row + (col * m)], tol, label);
        }
    }
}

static void expected_symm_d(char side, char uplo, int m, int n, double alpha, const double *a, int lda, const double *b,
                            int ldb, double beta, const double *c_in, int ldc, double *expected) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;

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

static void test_dsymm_alpha_zero_scales_c_by_beta(void) {
    TEST_SUITE("DSYMM basic");
    TEST_CASE("cblas_dsymm: alpha zero reduces to beta scaling of C");
    {
        double a[4] = {4.0, 0.0, 2.0, 5.0};
        double b[4] = {1.0, -2.0, 0.5, 3.0};
        double c[4] = {1.0, 0.5, -1.5, 2.0};
        double expected[4];

        (void)a;
        (void)b;
        for (int idx = 0; idx < 4; ++idx) {
            expected[idx] = -0.5 * c[idx];
        }

        cblas_dsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, 0.0, a, 2, b, 2, -0.5, c, 2);
        assert_matrix_close_d(c, expected, 2, 2, 2, 1.0e-12, "alpha zero beta scale");
    }
}

static void test_dsymm_left_upper_ignores_lower_garbage(void) {
    TEST_CASE("cblas_dsymm: left upper storage ignores lower triangle garbage");
    {
        double a[9] = {6.0, 50.0, -30.0, 1.0, 5.0, 11.0, -0.5, 2.0, 4.0};
        double b[6] = {1.0, -2.0, 0.75, 3.0, -1.0, 2.5};
        double c[6] = {0.5, -1.0, 3.0, 2.0, -0.5, 1.5};
        double c_in[6];
        double expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_d('L', 'U', 3, 2, 1.25, a, 3, b, 3, -0.75, c_in, 3, expected);
        cblas_dsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, 1.25, a, 3, b, 3, -0.75, c, 3);
        assert_matrix_close_d(c, expected, 3, 2, 3, 1.0e-12, "left upper explicit");
    }
}

static void test_dsymm_right_lower_matches_explicit_product(void) {
    TEST_CASE("cblas_dsymm: right lower storage matches explicit symmetric product");
    {
        double a[9] = {2.0, 1.0, -0.5, 40.0, 3.0, 2.5, -12.0, 15.0, 5.0};
        double b[6] = {1.0, 0.25, -2.5, 3.0, -1.0, 0.75};
        double c[6] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0};
        double c_in[6];
        double expected[6];

        memcpy(c_in, c, sizeof(c));
        expected_symm_d('R', 'L', 2, 3, -0.5, a, 3, b, 2, 0.75, c_in, 2, expected);
        cblas_dsymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 3, -0.5, a, 3, b, 2, 0.75, c, 2);
        assert_matrix_close_d(c, expected, 2, 3, 2, 1.0e-12, "right lower explicit");
    }
}

static void test_dsymm_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_dsymm: upper and lower storage produce the same result for the same symmetric matrix");
    {
        double upper[9] = {3.0, 99.0, -50.0, 1.5, 4.0, 25.0, -2.0, 0.75, 6.0};
        double lower[9] = {3.0, 1.5, -2.0, -33.0, 4.0, 0.75, 14.0, 18.0, 6.0};
        double b[6] = {1.0, -1.5, 0.25, 2.5, -0.5, 1.25};
        double c_upper[6] = {0.5, 1.0, -2.0, 0.75, -1.0, 2.0};
        double c_lower[6];

        memcpy(c_lower, c_upper, sizeof(c_upper));
        cblas_dsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 3, 2, 1.0, upper, 3, b, 3, 0.5, c_upper, 3);
        cblas_dsymm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_LOWER, 3, 2, 1.0, lower, 3, b, 3, 0.5, c_lower, 3);
        assert_matrix_close_d(c_upper, c_lower, 3, 2, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_dsymm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_dsymm: row-major left upper matches col-major right lower for square matrices");
    {
        double a[4] = {2.0, 1.0, 0.0, 5.0};
        double b_col[4] = {1.0, 2.0, -1.0, 0.5};
        double c_col[4] = {0.25, -0.75, 2.0, -1.5};
        double b_row[4];
        double c_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        memcpy(c_row, c_col, sizeof(c_col));
        cblas_dsymm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, 2, 2, 1.0, a, 2, b_col, 2, 0.5, c_col, 2);
        cblas_dsymm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, 2, 2, 1.0, a, 2, b_row, 2, 0.5, c_row, 2);
        assert_matrix_close_d(c_row, c_col, 2, 2, 2, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_dsymm_alpha_zero_scales_c_by_beta();
    test_dsymm_left_upper_ignores_lower_garbage();
    test_dsymm_right_lower_matches_explicit_product();
    test_dsymm_upper_and_lower_storage_agree();
    test_dsymm_row_major_flip_matches_col_major();
    print_test_summary("dsymm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

