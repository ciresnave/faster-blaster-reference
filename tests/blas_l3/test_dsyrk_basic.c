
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

static double syrk_product_d(const double *a, int lda, char trans, int row, int col, int index) {
    if (trans == 'N' || trans == 'n') {
        return a[row + (index * lda)] * a[col + (index * lda)];
    }

    return a[index + (row * lda)] * a[index + (col * lda)];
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

static void expected_syrk_d(char uplo, char trans, int n, int k, double alpha, const double *a, int lda, double beta,
                            const double *c_in, int ldc, double *expected) {
    for (int col = 0; col < n; ++col) {
        int row_start = (uplo == 'U' || uplo == 'u') ? 0 : col;
        int row_end = (uplo == 'U' || uplo == 'u') ? col : (n - 1);

        for (int row = row_start; row <= row_end; ++row) {
            double sum = 0.0;

            for (int index = 0; index < k; ++index) {
                sum += syrk_product_d(a, lda, trans, row, col, index);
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

static void test_dsyrk_k_zero_scales_triangle_by_beta(void) {
    TEST_SUITE("DSYRK basic");
    TEST_CASE("cblas_dsyrk: k=0 still scales stored triangle by beta");
    {
        double a[1] = {123.0};
        double c[9] = {NAN, 9.0, 8.0, -0.0, INFINITY, 7.0, -INFINITY, 1.0, -1.0};
        double c_in[9];
        double expected[9] = {0};
        double expected_storage[9];

        memcpy(c_in, c, sizeof(c));
        expected_syrk_d('U', 'N', 3, 0, 2.0, a, 3, -0.5, c_in, 3, expected);
        memcpy(expected_storage, c_in, sizeof(c_in));
        expected_storage[0] = expected[0];
        expected_storage[3] = expected[3];
        expected_storage[4] = expected[4];
        expected_storage[6] = expected[6];
        expected_storage[7] = expected[7];
        expected_storage[8] = expected[8];

        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 0, 2.0, a, 3, -0.5, c, 3);
        ASSERT_TRUE(compare_double_array_ieee(c, expected_storage, 9, 0.0), "k zero beta scale");
    }
}

static void test_dsyrk_upper_no_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_dsyrk: upper no-transpose matches explicit symmetric rank-k update");
    {
        double a[6] = {1.0, -1.5, 0.25, 2.5, -0.5, 1.25};
        double c[9] = {0.5, 1.0, -2.0, 0.75, -1.0, 2.0, 4.0, 1.25, -0.25};
        double c_in[9];
        double expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syrk_d('U', 'N', 3, 2, 1.25, a, 3, -0.5, c_in, 3, expected);
        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 1.25, a, 3, -0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'U', 1.0e-12, "upper no-trans");
    }
}

static void test_dsyrk_lower_trans_matches_explicit_formula(void) {
    TEST_CASE("cblas_dsyrk: lower transpose matches explicit symmetric rank-k update");
    {
        double a[6] = {1.0, 0.25, -2.5, 3.0, -1.0, 0.75};
        double c[9] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0, 3.0, -2.0, 0.5};
        double c_in[9];
        double expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syrk_d('L', 'T', 3, 2, 0.75, a, 2, 0.5, c_in, 3, expected);
        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, 0.75, a, 2, 0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'L', 1.0e-12, "lower trans");
    }
}

static void test_dsyrk_conjugate_transpose_alias_matches_formula(void) {
    TEST_CASE("cblas_dsyrk: real conjugate-transpose alias matches transpose formula");
    {
        double a[6] = {1.0, 0.25, -2.5, 3.0, -1.0, 0.75};
        double c[9] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0, 3.0, -2.0, 0.5};
        double c_in[9];
        double expected[9] = {0};

        memcpy(c_in, c, sizeof(c));
        expected_syrk_d('L', 'C', 3, 2, 0.75, a, 2, 0.5, c_in, 3, expected);
        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_LOWER, 113, 3, 2, 0.75, a, 2, 0.5, c, 3);
        assert_triangle_close_d(c, expected, 3, 3, 'L', 1.0e-12, "lower conjugate alias");
    }
}

static void test_dsyrk_upper_and_lower_storage_agree(void) {
    TEST_CASE("cblas_dsyrk: upper and lower storage produce the same symmetric matrix");
    {
        double c_seed[9] = {0.5, 0.75, 3.0, 0.75, -1.0, 1.5, 3.0, 1.5, -0.25};
        double c_upper[9];
        double c_lower[9];
        double a[6] = {1.0, -1.5, 0.25, 2.5, -0.5, 1.25};
        double full_upper[9];
        double full_lower[9];

        memcpy(c_upper, c_seed, sizeof(c_seed));
        memcpy(c_lower, c_seed, sizeof(c_seed));
        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 1.0, a, 3, 0.5, c_upper, 3);
        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, 3, 2, 1.0, a, 3, 0.5, c_lower, 3);
        reconstruct_symmetric_d(c_upper, 3, 3, 'U', full_upper);
        reconstruct_symmetric_d(c_lower, 3, 3, 'L', full_lower);
        assert_full_matrix_close_d(full_upper, full_lower, 3, 1.0e-12, "upper lower equivalence");
    }
}

static void test_dsyrk_row_major_flip_matches_col_major(void) {
    TEST_CASE("cblas_dsyrk: row-major upper/no-trans matches col-major lower/trans");
    {
        double a[6] = {1.0, 0.25, -2.5, 3.0, -1.0, 0.75};
        double c_col[9] = {0.25, -1.5, 2.0, -0.5, 1.25, 0.0, 3.0, -2.0, 0.5};
        double c_row[9];

        memcpy(c_row, c_col, sizeof(c_col));
        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, 3, 2, 0.75, a, 2, 0.5, c_col, 3);
        cblas_dsyrk(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 3, 2, 0.75, a, 2, 0.5, c_row, 3);
        assert_triangle_close_d(c_row, c_col, 3, 3, 'L', 1.0e-12, "row-major flip raw");
    }
}

static void test_dsyrk_zero_dimension_quick_return_leaves_c_unchanged(void) {
    TEST_CASE("cblas_dsyrk: zero dimension quick return leaves C unchanged");
    {
        double a[1] = {123.0};
        double c[4] = {NAN, -0.0, INFINITY, -INFINITY};
        double expected[4] = {NAN, -0.0, INFINITY, -INFINITY};

        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 0, 2, 1.25, a, 1, -0.5, c, 2);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "zero dimension");
    }
}

static void test_dsyrk_invalid_ldc_leaves_c_unchanged(void) {
    TEST_CASE("cblas_dsyrk: invalid ldc leaves C unchanged");
    {
        double a[4] = {1.0, -2.0, 0.5, 3.0};
        double c[4] = {NAN, -0.0, INFINITY, -INFINITY};
        double expected[4] = {NAN, -0.0, INFINITY, -INFINITY};

        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, 2, 2, 1.25, a, 2, -0.5, c, 0);
        ASSERT_TRUE(compare_double_array_ieee(c, expected, 4, 0.0), "invalid ldc");
    }
}

static void test_dsyrk_offset_triangle_matches_expected(void) {
    TEST_CASE("cblas_dsyrk: embedded upper triangle with padded leading dimensions matches expected");
    {
        int n = 2;
        int k = 2;
        int lda = 3;
        int ldc = 4;
        double alpha = 1.25;
        double beta = -0.5;
        double a_storage[8] = {50.0, 1.0, -1.5, 41.0, 0.25, 2.5, 42.0, 51.0};
        double c_storage[10] = {70.0, 0.5, 71.0, 72.0, 73.0, -1.0, 2.0, 74.0, 75.0, 76.0};
        double a_expected[8];
        double c_expected[10];
        double c_in[10];
        double expected[4] = {0};

        memcpy(a_expected, a_storage, sizeof(a_storage));
        memcpy(c_expected, c_storage, sizeof(c_storage));
        memcpy(c_in, c_storage, sizeof(c_storage));
        expected_syrk_d('U', 'N', n, k, alpha, &a_storage[1], lda, beta, &c_in[1], ldc, expected);
        c_expected[1] = expected[0];
        c_expected[5] = expected[2];
        c_expected[6] = expected[3];

        cblas_dsyrk(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, n, k, alpha, &a_storage[1], lda, beta, &c_storage[1],
                    ldc);

        ASSERT_TRUE(compare_double_array_ieee(a_storage, a_expected, 8, 0.0), "embedded upper A storage preserved");
        ASSERT_TRUE(compare_double_array_ieee(c_storage, c_expected, 10, 1.0e-12),
                    "embedded upper C storage matches expected");
    }
}

int main(void) {
    srand(42);
    test_dsyrk_k_zero_scales_triangle_by_beta();
    test_dsyrk_upper_no_trans_matches_explicit_formula();
    test_dsyrk_lower_trans_matches_explicit_formula();
    test_dsyrk_conjugate_transpose_alias_matches_formula();
    test_dsyrk_upper_and_lower_storage_agree();
    test_dsyrk_row_major_flip_matches_col_major();
    test_dsyrk_zero_dimension_quick_return_leaves_c_unchanged();
    test_dsyrk_invalid_ldc_leaves_c_unchanged();
    test_dsyrk_offset_triangle_matches_expected();
    print_test_summary("dsyrk basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
