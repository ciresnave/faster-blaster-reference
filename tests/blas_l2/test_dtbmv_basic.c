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
    CBLAS_LOWER = 122,
    CBLAS_NON_UNIT = 131,
    CBLAS_UNIT = 132
};

static double triangular_banded_entry_d(const double *a, int lda, int k, int upper, int unit_diag, int row, int col) {
    int column_offset = col * lda;

    if (row == col) {
        if (unit_diag) {
            return 1.0;
        }

        return upper ? a[k + column_offset] : a[column_offset];
    }

    if (upper) {
        if (row < col && (col - row) <= k) {
            return a[(k + row - col) + column_offset];
        }
    } else {
        if (row > col && (row - col) <= k) {
            return a[(row - col) + column_offset];
        }
    }

    return 0.0;
}

static void assert_vector_close_d(const double *actual, const double *expected, int n, int incx, double tol,
                                  const char *prefix) {
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int i = 0; i < n; ++i) {
        char label[96];

        snprintf(label, sizeof(label), "%s x[%d]", prefix, i);
        ASSERT_EQ_DBL(actual[x_start + (i * incx)], expected[x_start + (i * incx)], tol, label);
    }
}

static void apply_tbmv_expected_d(char uplo, char trans, char diag, int n, int k, const double *a, int lda,
                                  const double *x, int incx, double *expected) {
    int upper = (uplo == 'U' || uplo == 'u');
    int unit_diag = (diag == 'U' || diag == 'u');
    int x_start = (incx > 0) ? 0 : (1 - n) * incx;

    for (int row = 0; row < n; ++row) {
        double sum = 0.0;

        for (int col = 0; col < n; ++col) {
            double a_val;

            if (trans == 'N' || trans == 'n') {
                a_val = triangular_banded_entry_d(a, lda, k, upper, unit_diag, row, col);
            } else {
                int source_row = col;
                int source_col = row;

                a_val = triangular_banded_entry_d(a, lda, k, upper, unit_diag, source_row, source_col);
            }

            sum += a_val * x[x_start + (col * incx)];
        }

        expected[x_start + (row * incx)] = sum;
    }
}

static void test_dtbmv_upper_unit_diagonal_ignores_stored_diagonal(void) {
    TEST_SUITE("DTBMV basic");
    TEST_CASE("cblas_dtbmv: unit diagonal ignores stored upper-band diagonal values");
    {
        double a[6] = {0.0, 9.0, 1.0, 7.0, -0.5, 5.0};
        double x[3] = {1.0, 2.0, -0.25};
        double expected[3];

        apply_tbmv_expected_d('U', 'N', 'U', 3, 1, a, 2, x, 1, expected);
        cblas_dtbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_UNIT, 3, 1, a, 2, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "unit diag");
    }
}

static void test_dtbmv_transpose_matches_expected(void) {
    TEST_CASE("cblas_dtbmv: transpose uses the transposed band structure");
    {
        double a[6] = {0.0, 2.0, 1.0, 4.0, -0.75, 5.0};
        double x[3] = {1.0, -1.0, 0.5};
        double expected[3];

        apply_tbmv_expected_d('U', 'T', 'N', 3, 1, a, 2, x, 1, expected);
        cblas_dtbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "transpose");
    }
}

static void test_dtbmv_lower_negative_stride(void) {
    TEST_CASE("cblas_dtbmv: lower-band no-transpose supports negative stride");
    {
        double a[6] = {2.0, 1.0, 3.0, -1.5, 6.0, 0.0};
        double x[3] = {3.0, -2.0, 1.0};
        double expected[3];

        apply_tbmv_expected_d('L', 'N', 'N', 3, 1, a, 2, x, -1, expected);
        cblas_dtbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a, 2, x, -1);
        assert_vector_close_d(x, expected, 3, -1, 1.0e-12, "lower neg stride");
    }
}

static void test_dtbmv_row_major_flips_uplo_and_transpose(void) {
    TEST_CASE("cblas_dtbmv: row-major upper/no-trans matches lower/transpose col-major");
    {
        double a_lower[6] = {2.0, -1.0, 3.0, 0.75, 4.0, 0.0};
        double x_col[3] = {1.0, -2.0, 0.75};
        double x_row[3];

        memcpy(x_row, x_col, sizeof(x_col));
        cblas_dtbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_col, 1);
        cblas_dtbmv(CBLAS_ROW_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 1, a_lower, 2, x_row, 1);
        assert_vector_close_d(x_row, x_col, 3, 1, 1.0e-12, "row-major flip");
    }
}

static void test_dtbmv_k_equals_zero_uses_diagonal_only(void) {
    TEST_CASE("cblas_dtbmv: k = 0 diagonal-only band uses only diagonal entries");
    {
        double a[3] = {2.0, -3.0, 4.5};
        double x[3] = {1.5, -2.0, 0.25};
        double expected[3];

        apply_tbmv_expected_d('L', 'N', 'N', 3, 0, a, 1, x, 1, expected);
        cblas_dtbmv(CBLAS_COL_MAJOR, CBLAS_LOWER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 3, 0, a, 1, x, 1);
        assert_vector_close_d(x, expected, 3, 1, 1.0e-12, "k=0 diagonal");
    }
}

static void test_dtbmv_zero_dimension_quick_return_leaves_x_unchanged(void) {
    TEST_CASE("cblas_dtbmv: zero-dimension quick return leaves x unchanged");
    {
        double a[1] = {INFINITY};
        double x[3] = {NAN, -0.0, DBL_TRUE_MIN};
        double original[3] = {NAN, -0.0, DBL_TRUE_MIN};

        cblas_dtbmv(CBLAS_COL_MAJOR, CBLAS_UPPER, CBLAS_NO_TRANS, CBLAS_NON_UNIT, 0, 0, a, 1, x, 1);
        ASSERT_TRUE(compare_double_array_ieee(x, original, 3, 0.0), "zero-dimension x");
    }
}

int main(void) {
    srand(42);
    test_dtbmv_upper_unit_diagonal_ignores_stored_diagonal();
    test_dtbmv_transpose_matches_expected();
    test_dtbmv_lower_negative_stride();
    test_dtbmv_row_major_flips_uplo_and_transpose();
    test_dtbmv_k_equals_zero_uses_diagonal_only();
    test_dtbmv_zero_dimension_quick_return_leaves_x_unchanged();
    print_test_summary("dtbmv basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}

