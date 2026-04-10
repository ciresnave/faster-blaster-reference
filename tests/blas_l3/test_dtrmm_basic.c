#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <string.h>

enum {
    CBLAS_ROW_MAJOR = 101,
    CBLAS_COL_MAJOR = 102,
    CBLAS_LEFT = 141,
    CBLAS_RIGHT = 142,
    CBLAS_NO_TRANS = 111,
    CBLAS_TRANS = 112,
    CBLAS_UPPER = 121,
    CBLAS_LOWER = 122,
    CBLAS_NON_UNIT = 131,
    CBLAS_UNIT = 132
};

static double triangular_dense_entry_d(const double *a, int lda, int upper, int unit_diag, int row, int col) {
    if (row == col) {
        return unit_diag ? 1.0 : a[row + (col * lda)];
    }

    if (upper) {
        return (row < col) ? a[row + (col * lda)] : 0.0;
    }

    return (row > col) ? a[row + (col * lda)] : 0.0;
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

static void apply_trmm_expected_d(char side, char uplo, char transa, char diag, int m, int n, double alpha,
                                  const double *a, int lda, const double *b, int ldb, double *out) {
    int left = (side == 'L' || side == 'l');
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');

    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < m; ++row) {
            double sum = 0.0;

            if (left) {
                for (int k = 0; k < m; ++k) {
                    double a_val = (transa == 'N' || transa == 'n')
                                       ? triangular_dense_entry_d(a, lda, upper, unit_diag, row, k)
                                       : triangular_dense_entry_d(a, lda, upper, unit_diag, k, row);
                    sum += a_val * b[k + (col * ldb)];
                }
            } else {
                for (int k = 0; k < n; ++k) {
                    double a_val = (transa == 'N' || transa == 'n')
                                       ? triangular_dense_entry_d(a, lda, upper, unit_diag, k, col)
                                       : triangular_dense_entry_d(a, lda, upper, unit_diag, col, k);
                    sum += b[row + (k * ldb)] * a_val;
                }
            }

            out[row + (col * m)] = alpha * sum;
        }
    }
}

static void test_dtrmm_alpha_zero_zeros_output(void) {
    TEST_SUITE("DTRMM basic");
    TEST_CASE("cblas_dtrmm: alpha zero clears the output matrix");
    {
        double a[4] = {7.0, 0.0, -1.0, 3.0};
        double b[4] = {1.0, 3.0, -2.0, 4.0};
        double expected[4] = {0.0, 0.0, 0.0, 0.0};

        cblas_dtrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 0.0, a, 2, b, 2);
        assert_matrix_close_d(b, expected, 2, 2, 2, 1.0e-12, "alpha zero");
    }
}

static void test_dtrmm_left_upper_unit_diagonal(void) {
    TEST_CASE("cblas_dtrmm: left upper unit diagonal ignores stored diagonal values");
    {
        double a[9] = {9.0, 0.0, 0.0, 1.0, 7.0, 0.0, -0.5, 5.0, 3.0};
        double b[6] = {1.0, 2.0, -0.25, 0.5, -1.0, 3.0};
        double original[6];
        double expected[6];

        memcpy(original, b, sizeof(b));
        cblas_dtrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 2, 1.0, a, 3, b, 3);
        apply_trmm_expected_d('L', 'U', 'N', 'U', 3, 2, 1.0, a, 3, original, 3, expected);
        assert_matrix_close_d(b, expected, 3, 2, 3, 1.0e-12, "left unit diag");
    }
}

static void test_dtrmm_left_upper_transpose(void) {
    TEST_CASE("cblas_dtrmm: left upper transpose matches explicit triangular multiply");
    {
        double a[9] = {2.0, 0.0, 0.0, 1.0, 4.0, 0.0, -0.75, 5.0, 3.0};
        double b[6] = {1.0, -1.0, 0.5, 2.0, 1.5, -0.5};
        double original[6];
        double expected[6];

        memcpy(original, b, sizeof(b));
        cblas_dtrmm(CBLAS_COL_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 2, 1.0, a, 3, b, 3);
        apply_trmm_expected_d('L', 'U', 'T', 'N', 3, 2, 1.0, a, 3, original, 3, expected);
        assert_matrix_close_d(b, expected, 3, 2, 3, 1.0e-12, "left transpose");
    }
}

static void test_dtrmm_right_lower_nonunit(void) {
    TEST_CASE("cblas_dtrmm: right lower no-transpose matches explicit triangular multiply");
    {
        double a[4] = {2.0, 1.0, 0.0, 3.0};
        double b[6] = {3.0, -2.0, 1.0, 0.25, 2.5, -0.75};
        double original[6];
        double expected[6];

        memcpy(original, b, sizeof(b));
        cblas_dtrmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 2, 0.5, a, 2, b, 3);
        apply_trmm_expected_d('R', 'L', 'N', 'N', 3, 2, 0.5, a, 2, original, 3, expected);
        assert_matrix_close_d(b, expected, 3, 2, 3, 1.0e-12, "right lower");
    }
}

static void test_dtrmm_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_dtrmm: row-major left upper no-trans matches col-major right lower transpose for square matrices");
    {
        double a[4] = {2.0, -1.0, 0.0, 3.0};
        double b_col[4] = {1.0, -2.0, 0.75, -1.5};
        double b_row[4];

        memcpy(b_row, b_col, sizeof(b_col));
        cblas_dtrmm(CBLAS_COL_MAJOR, CBLAS_RIGHT, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 2, 2, 1.0, a, 2, b_col, 2);
        cblas_dtrmm(CBLAS_ROW_MAJOR, CBLAS_LEFT, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 2, 2, 1.0, a, 2, b_row,
                    2);
        assert_matrix_close_d(b_row, b_col, 2, 2, 2, 1.0e-12, "row-major flip");
    }
}

int main(void) {
    srand(42);
    test_dtrmm_alpha_zero_zeros_output();
    test_dtrmm_left_upper_unit_diagonal();
    test_dtrmm_left_upper_transpose();
    test_dtrmm_right_lower_nonunit();
    test_dtrmm_row_major_flip_matches_col_major();
    print_test_summary("dtrmm basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

