
#include "../test_common.h"
#include <blas_reference.h>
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

static double syr2k_term1_d(const double *a, int lda, const double *b, int ldb, char trans, int row, int col,
                            int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * b[col + (index * ldb)];
    }

    return a[index + (row * lda)] * b[index + (col * ldb)];
}

static double syr2k_term2_d(const double *a, int lda, const double *b, int ldb, char trans, int row, int col,
                            int index) {
    if (trans == 'N' || trans == 'n') {
        return b[row + (index * ldb)] * a[col + (index * lda)];
    }

    return b[index + (row * ldb)] * a[index + (col * lda)];
}

static void assert_triangle_close_d(const double *actual, const double *expected, int n, int ldc, char uplo, double tol,
                                    const char *prefix) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * ldc)], expected[row + (col * n)], tol, label);
        }
    }
}

static void reconstruct_symmetric_d(const double *stored, int n, int ldc, char uplo, double *full) {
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

static void expected_syr2k_d(char uplo, char trans, int n, int k, double alpha, const double *a, int lda,
                             const double *b, int ldb, double beta, const double *c_in, int ldc, double *expected) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double sum = 0.0;

            for (int index = 0; index < k; ++index) {
                sum += syr2k_term1_d(a, lda, b, ldb, trans, row, col, index);
                sum += syr2k_term2_d(a, lda, b, ldb, trans, row, col, index);
            }

            expected[row + (col * n)] = (alpha * sum) + (beta * c_in[row + (col * ldc)]);
        }
    }
}

static void assert_full_matrix_close_d(const double *actual, const double *expected, int n, double tol,
                                       const char *prefix) {
    for (int col = 0; col < n; ++col) {
        for (int row = 0; row < n; ++row) {
            char label[96];
            snprintf(label, sizeof(label), "%s(%d,%d)", prefix, row, col);
            ASSERT_EQ_DBL(actual[row + (col * n)], expected[row + (col * n)], tol, label);
        }
    }
}

static void test_dsyr2k_k_zero_scales_triangle_by_beta(void) {
    TEST_SUITE("DSYR2K basic");
    TEST_CASE("cblas_dsyr2k: k=0 still scales stored triangle by beta");
    {
        double a[1] = {123.0};
        double b[1] = {-42.0};
        double c[9] = {1.0, 9.0, 8.0, 0.5, -1.5, 7.0, -6.0, 3.5, 2.0};
        double expected[9] = {0};

        expected[0] = 1.0 * -0.5;
        expected[1 + (1 * 3)] = -1.5 * -0.5;
        expected[2 + (2 * 3)] = 2.0 * -0.5;
        expected[0 + (1 * 3)] = 0.5 * -0.5;
        expected[0 + (2 * 3)] = -6.0 * -0.5;
        expected[1 + (2 * 3)] = 3.5 * -0.5;

        cblas_dsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 0, 2.0, a, 3, b, 3, -0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'U', 1.0e-12, "k zero beta scale");
    }
}

static void test_dsyr2k_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_dsyr2k: upper no-transpose matches explicit symmetric rank-2k update");
    {
        double a[6] = {1.0, -1.5, 0.25, 2.5, -0.5, 1.25};
        double b[6] = {-0.25, 0.75, 2.0, 1.0, -1.5, 0.5};
        double c[9] = {0.5, 1.0, -2.0, 0.75, -1.0, 2.0, 4.0, 1.25, -0.25};
        double c_in[9];
        double expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_d('U', 'N', 3, 2, 1.25, a, 3, b, 3, -0.5, c_in, 3, expected);
        cblas_dsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 1.25, a, 3, b, 3, -0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'U', 1.0e-12, "upper no-trans");
    }
}

static void test_dsyr2k_lower_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_dsyr2k: lower transpose matches explicit symmetric rank-2k update");
    {
        double a[6] = {1.0, 0.25, -2.5, 3.0, -1.0, 0.75};
        double b[6] = {-1.5, 2.0, 0.5, 1.25, -0.75, 3.0};
        double c[9] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0, 3.0, -2.0, 0.5};
        double c_in[9];
        double expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syr2k_d('L', 'T', 3, 2, 0.75, a, 2, b, 2, 0.5, c_in, 3, expected);
        cblas_dsyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, 0.75, a, 2, b, 2, 0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'L', 1.0e-12, "lower trans");
    }
}

static void test_dsyr2k_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_dsyr2k: upper and lower storage produce the same symmetric matrix");
    {
        double c_seed[9] = {0.5, 0.75, 3.0, 0.75, -1.0, 1.5, 3.0, 1.5, -0.25};
        double c_upper[9];
        double c_lower[9];
        double a[6] = {1.0, -1.5, 0.25, 2.5, -0.5, 1.25};
        double b[6] = {-0.25, 0.75, 2.0, 1.0, -1.5, 0.5};
        double full_upper[9];
        double full_lower[9];

        memcpy(c_upper, c_seed, sizeof(c_seed));
        memcpy(c_lower, c_seed, sizeof(c_seed));
        cblas_dsyr2k(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 1.0, a, 3, b, 3, 0.5, c_upper, 3);
        cblas_dsyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, 1.0, a, 3, b, 3, 0.5, c_lower, 3);
        reconstruct_symmetric_d(c_upper, 3, 3, 'U', full_upper);
        reconstruct_symmetric_d(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_d(full_upper, full_lower, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_dsyr2k_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_dsyr2k: row-major upper/no-trans matches col-major lower/trans with swapped A/B");
    {
        double a[6] = {1.0, 0.25, -2.5, 3.0, -1.0, 0.75};
        double b[6] = {-1.5, 2.0, 0.5, 1.25, -0.75, 3.0};
        double c_col[9] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0, 3.0, -2.0, 0.5};
        double c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_dsyr2k(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, 0.75, b, 2, a, 2, 0.5, c_col, 3);
        cblas_dsyr2k(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 0.75, a, 2, b, 2, 0.5, c_row, 3);
        assert_triangle_close_d(c_row, c_col, 3, 3, 'L', 1.0e-12, "row-major flip raw");
    }
}

int main(void) {
    srand(42);
    test_dsyr2k_k_zero_scales_triangle_by_beta();
    test_dsyr2k_upper_no_trans_matches_explicit_formula();
    test_dsyr2k_lower_trans_matches_explicit_formula();
    test_dsyr2k_upper_and_lower_storage_agree();
    test_dsyr2k_row_major_flip_matches_col_major();
    print_test_summary("dsyr2k basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

